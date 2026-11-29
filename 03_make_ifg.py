# Attribution:
# - snaphu-py (BSD-3-Clause, NASA JPL / Caltech): https://github.com
#   Wraps Stanford SNAPHU (Curtis W. Chen & Howard A. Zebker)
# - SciPy (BSD-3-Clause): https://github.com
# - Rasterio (BSD-3-Clause): https://github.com

import os
import glob
import numpy as np
import h5py
import snaphu
import rasterio
from rasterio.transform import from_origin
from scipy.ndimage import uniform_filter


def multilook(arr, looks_y=6, looks_x=3):
    """Block-average 2D array while ignoring NaNs (6x3 looks ~ 30m x 30m NISAR pixel)."""
    h, w = arr.shape
    new_h = h // looks_y
    new_w = w // looks_x
    trimmed = arr[: new_h * looks_y, : new_w * looks_x]
    reshaped = trimmed.reshape(new_h, looks_y, new_w, looks_x)
    with np.errstate(invalid="ignore"):
        return np.nanmean(reshaped, axis=(1, 3))


def save_geotiff(path, data, epsg, transform, nodata=np.nan):
    height, width = data.shape
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=height,
        width=width,
        count=1,
        dtype="float32",
        crs=f"EPSG:{epsg}",
        transform=transform,
        nodata=nodata,
        compress="ZSTD",
        predictor=3,
    ) as dst:
        dst.write(data.astype(np.float32), 1)


def main():
    track_dir = os.path.join("outputs", "chips", "ASCENDING_track_003")
    chip_files = sorted(glob.glob(os.path.join(track_dir, "*_chip.h5")))

    if len(chip_files) < 2:
        raise RuntimeError(f"Need at least 2 chips in {track_dir}, found {len(chip_files)}")

    file_ref = chip_files[-2]
    file_sec = chip_files[-1]

    with h5py.File(file_ref, "r") as f1, h5py.File(file_sec, "r") as f2:
        slc1 = f1["slc"][:]
        slc2 = f2["slc"][:]
        x1 = f1["xCoordinates"][:]
        y1 = f1["yCoordinates"][:]
        epsg = int(f1.attrs["epsg"])
        dx = float(f1.attrs["dx_m"])
        dy = float(f1.attrs["dy_m"])
        date1 = str(f1.attrs["acquisition_date"])
        date2 = str(f2.attrs["acquisition_date"])

        if slc1.shape != slc2.shape:
            raise ValueError(f"Shape mismatch: {slc1.shape} vs {slc2.shape}")

    pair_id = f"{date1}_{date2}"
    ifg_dir = os.path.join("outputs", "ifg_test", f"ASC_T003_{pair_id}")
    os.makedirs(ifg_dir, exist_ok=True)
    print(f"Building test interferogram: {pair_id} | Raw shape: {slc1.shape}")

    # Mask zero-padded borders as NaN
    slc1 = np.where(np.abs(slc1) == 0, np.nan + 1j * np.nan, slc1)
    slc2 = np.where(np.abs(slc2) == 0, np.nan + 1j * np.nan, slc2)

    # 1. Cross-multiply complex SLCs and multilook (6x3 -> ~30m square pixels)
    looks_y, looks_x = 6, 3
    ifg_ml = multilook(slc1 * np.conj(slc2), looks_y, looks_x)
    pwr1_ml = multilook(np.abs(slc1) ** 2, looks_y, looks_x)
    pwr2_ml = multilook(np.abs(slc2) ** 2, looks_y, looks_x)

    valid_mask = np.isfinite(ifg_ml) & (pwr1_ml > 0) & (pwr2_ml > 0)

    # 2. Estimate spatial coherence over a 5x5 window
    ifg_zero = np.where(valid_mask, ifg_ml, 0.0 + 0.0j)
    p1_zero = np.where(valid_mask, pwr1_ml, 0.0)
    p2_zero = np.where(valid_mask, pwr2_ml, 0.0)

    num_real = uniform_filter(ifg_zero.real, size=5)
    num_imag = uniform_filter(ifg_zero.imag, size=5)
    den = np.sqrt(uniform_filter(p1_zero, size=5) * uniform_filter(p2_zero, size=5)) + 1e-12
    coherence = np.clip(np.hypot(num_real, num_imag) / den, 0.0, 1.0)
    coherence = np.where(valid_mask, coherence, 0.0)

    # 3. Complex phase smoothing (3x3)
    filt_real = uniform_filter(ifg_zero.real, size=3)
    filt_imag = uniform_filter(ifg_zero.imag, size=3)
    wrapped_phase = np.angle(filt_real + 1j * filt_imag)

    # Dynamic water & low-coherence mask (Berbice River & Atlantic coast)
    water_or_noise = (~valid_mask) | (coherence < 0.20)
    coh_for_snaphu = np.where(water_or_noise, 0.001, coherence).astype(np.float32)
    ifg_for_snaphu = np.where(water_or_noise, 0.0 + 0.0j, np.exp(1j * wrapped_phase)).astype(np.complex64)

    # Compute multilooked GeoTIFF transform
    x_origin = float(x1.item(0)) - dx / 2.0
    y_origin = float(y1.item(0)) + dy / 2.0
    transform = from_origin(x_origin, y_origin, dx * looks_x, dy * looks_y)

    save_geotiff(os.path.join(ifg_dir, "wrapped_phase_rad.tif"), np.where(valid_mask, wrapped_phase, np.nan), epsg, transform)
    save_geotiff(os.path.join(ifg_dir, "coherence.tif"), np.where(valid_mask, coherence, np.nan), epsg, transform)

    # 4. Unwrap phase directly in Python via snaphu-py
    rows, cols = ifg_for_snaphu.shape
    print(f"Running snaphu.unwrap ({rows} x {cols} pixels)...")
    unw_phase, conncomp = snaphu.unwrap(
        ifg_for_snaphu,
        coh_for_snaphu,
        nlooks=looks_y * looks_x,
        cost="defo",
        init="mcf",
    )

    unw_masked = np.where(water_or_noise, np.nan, unw_phase)
    unw_tif = os.path.join(ifg_dir, "unwrapped_phase_rad.tif")
    save_geotiff(unw_tif, unw_masked, epsg, transform)

    mean_land_coh = float(np.nanmean(coherence[~water_or_noise]))
    print(f"[DONE] Mean land coherence: {mean_land_coh:.3f}")
    print(f"Inspect in QGIS: {unw_tif}")


if __name__ == "__main__":
    main()
