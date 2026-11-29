# Attribution:
# - MintPy (GPL-3.0, Zhang Yunjun et al., Univ. of Miami / Caltech):
#   https://github.com
# - snaphu-py (BSD-3-Clause, NASA JPL / Caltech):
#   https://github.com
# - SciPy / h5py / Rasterio (BSD-3-Clause)

import os
import glob
import subprocess
import numpy as np
import h5py
import snaphu
import rasterio
from rasterio.transform import from_origin
from scipy.ndimage import uniform_filter
from tqdm import tqdm


LOOKS_Y = 2
LOOKS_X = 2  # Updated dynamically below
COH_THRESH = 0.20
NISAR_WAVELENGTH_M = 0.2384035  # L-band (~1.2575 GHz)
INCIDENCE_ANGLE_DEG = 37.0      # Nominal NISAR mid-swath incidence angle


def multilook(arr, looks_y=LOOKS_Y, looks_x=LOOKS_X):
    h, w = arr.shape
    new_h = h // looks_y
    new_w = w // looks_x
    trimmed = arr[: new_h * looks_y, : new_w * looks_x]
    reshaped = trimmed.reshape(new_h, looks_y, new_w, looks_x)
    with np.errstate(invalid="ignore"):
        return np.nanmean(reshaped, axis=(1, 3))


def process_pair(file_ref, file_sec, pair_out_h5):
    if os.path.exists(pair_out_h5):
        return

    with h5py.File(file_ref, "r") as f1, h5py.File(file_sec, "r") as f2:
        slc1 = f1["slc"][:]
        slc2 = f2["slc"][:]

    slc1 = np.where(np.abs(slc1) == 0, np.nan + 1j * np.nan, slc1)
    slc2 = np.where(np.abs(slc2) == 0, np.nan + 1j * np.nan, slc2)

    ifg_ml = multilook(slc1 * np.conj(slc2))
    pwr1_ml = multilook(np.abs(slc1) ** 2)
    pwr2_ml = multilook(np.abs(slc2) ** 2)

    valid_mask = np.isfinite(ifg_ml) & (pwr1_ml > 0) & (pwr2_ml > 0)

    ifg_zero = np.where(valid_mask, ifg_ml, 0.0 + 0.0j)
    p1_zero = np.where(valid_mask, pwr1_ml, 0.0)
    p2_zero = np.where(valid_mask, pwr2_ml, 0.0)

    num_real = uniform_filter(ifg_zero.real, size=5)
    num_imag = uniform_filter(ifg_zero.imag, size=5)
    den = np.sqrt(uniform_filter(p1_zero, size=5) * uniform_filter(p2_zero, size=5)) + 1e-12
    coherence = np.clip(np.hypot(num_real, num_imag) / den, 0.0, 1.0)
    coherence = np.where(valid_mask, coherence, 0.0)

    filt_real = uniform_filter(ifg_zero.real, size=3)
    filt_imag = uniform_filter(ifg_zero.imag, size=3)
    wrapped_phase = np.angle(filt_real + 1j * filt_imag)

    water_or_noise = (~valid_mask) | (coherence < COH_THRESH)
    coh_snaphu = np.where(water_or_noise, 0.001, coherence).astype(np.float32)
    ifg_snaphu = np.where(water_or_noise, 0.0 + 0.0j, np.exp(1j * wrapped_phase)).astype(np.complex64)

    unw_phase, conncomp = snaphu.unwrap(
        ifg_snaphu,
        coh_snaphu,
        nlooks=LOOKS_Y * LOOKS_X,
        cost="defo",
        init="mcf",
    )

    unw_clean = np.where(water_or_noise, 0.0, unw_phase).astype(np.float32)
    coh_clean = np.where(valid_mask, coherence, 0.0).astype(np.float32)
    cc_clean = np.where(water_or_noise, 0, conncomp).astype(np.int16)

    with h5py.File(pair_out_h5, "w") as out:
        out.create_dataset("unwrapPhase", data=unw_clean, compression="gzip", compression_opts=4)
        out.create_dataset("coherence", data=coh_clean, compression="gzip", compression_opts=4)
        out.create_dataset("connectComponent", data=cc_clean, compression="gzip", compression_opts=4)


def build_mintpy_inputs(track_dir, work_dir):
    c40 = deduplicate_chips(sorted(glob.glob(os.path.join(track_dir, "*_4005_*_chip.h5"))))
    c20 = deduplicate_chips(sorted(glob.glob(os.path.join(track_dir, "*_2005_*_chip.h5"))))
    chip_files = c40 if len(c40) >= len(c20) else c20
    if len(chip_files) < 4:
        raise RuntimeError(f"Need at least 4 dates for SBAS stack, found {len(chip_files)}")

    # Extract grid metadata from the first chip
    with h5py.File(chip_files[0], "r") as f0:
        x_raw = f0["xCoordinates"][:]
        y_raw = f0["yCoordinates"][:]
        epsg = int(f0.attrs["epsg"])
        dx_raw = float(f0.attrs["dx_m"])
        LOOKS_X = 2 if dx_raw <= 6.0 else 1
        LOOKS_Y = 2
        dy_raw = float(f0.attrs["dy_m"])
        raw_h, raw_w = f0["slc"].shape

    rows = raw_h // LOOKS_Y
    cols = raw_w // LOOKS_X
    dx = dx_raw * LOOKS_X
    dy = dy_raw * LOOKS_Y
    x_first = float(x_raw.item(0)) - dx_raw / 2.0
    y_first = float(y_raw.item(0)) + dy_raw / 2.0

    # Build SBAS pair list: connect each date i to i+1 and i+2 (12-day & 24-day pairs)
    pairs = []
    for i in range(len(chip_files)):
        for step in (1, 2):
            if i + step < len(chip_files):
                d1 = os.path.basename(chip_files[i]).split("_")[0]
                d2 = os.path.basename(chip_files[i + step]).split("_")[0]
                pairs.append((d1, d2, chip_files[i], chip_files[i + step]))

    pairs_dir = os.path.join(work_dir, "pairs")
    inputs_dir = os.path.join(work_dir, "inputs")
    os.makedirs(pairs_dir, exist_ok=True)
    os.makedirs(inputs_dir, exist_ok=True)

    print(f"Processing {len(pairs)} SBAS interferogram pairs ({rows} x {cols} pixels)...")
    pair_h5_list = []
    with tqdm(pairs, desc="SBAS Unwrapping", unit="pair", ncols=100) as pbar:
        for d1, d2, f1, f2 in pbar:
            pbar.set_postfix_str(f"{d1}_{d2}")
            p_path = os.path.join(pairs_dir, f"{d1}_{d2}.h5")
            process_pair(f1, f2, p_path)
            pair_h5_list.append((d1, d2, p_path))

    # Assemble MintPy inputs/ifgramStack.h5
    num_ifgs = len(pair_h5_list)
    stack_path = os.path.join(inputs_dir, "ifgramStack.h5")
    print(f"Writing MintPy stack: {stack_path}")

    common_attrs = {
        "WAVELENGTH": str(NISAR_WAVELENGTH_M),
        "ALOOKS": str(LOOKS_Y),
        "RLOOKS": str(LOOKS_X),
        "EARTH_RADIUS": "6378137.0",
        "HEIGHT": "747000.0",
        "HEADING": "-12.0",
        "ORBIT_DIRECTION": "ASCENDING",
        "PLATFORM": "NISAR",
        "PROCESSOR": "isce",
        "EPSG": str(epsg),
        "X_FIRST": str(x_first),
        "Y_FIRST": str(y_first),
        "X_STEP": str(dx),
        "Y_STEP": str(-dy),
        "X_UNIT": "meters",
        "Y_UNIT": "meters",
        "FILE_TYPE": "ifgramStack",
        "UNIT": "radian", "WIDTH": str(cols), "LENGTH": str(rows), "FILE_LENGTH": str(rows),
    }

    with h5py.File(stack_path, "w") as st:
        for k, v in common_attrs.items():
            st.attrs[k] = v

        ds_unw = st.create_dataset("unwrapPhase", shape=(num_ifgs, rows, cols), dtype="float32", compression="gzip", compression_opts=4)
        ds_coh = st.create_dataset("coherence", shape=(num_ifgs, rows, cols), dtype="float32", compression="gzip", compression_opts=4)
        ds_cc = st.create_dataset("connectComponent", shape=(num_ifgs, rows, cols), dtype="int16", compression="gzip", compression_opts=4)

        date_arr = np.array([[d1.encode("utf-8"), d2.encode("utf-8")] for d1, d2, _ in pair_h5_list], dtype="S8")
        st.create_dataset("date", data=date_arr)
        st.create_dataset("bperp", data=np.zeros(num_ifgs, dtype="float32"))
        st.create_dataset("dropIfgram", data=np.ones(num_ifgs, dtype="bool"))

        for idx, (_, _, p_path) in enumerate(pair_h5_list):
            with h5py.File(p_path, "r") as pf:
                ds_unw[idx] = pf["unwrapPhase"][:]
                ds_coh[idx] = pf["coherence"][:]
                ds_cc[idx] = pf["connectComponent"][:]

    # Assemble MintPy inputs/geometryGeo.h5
    geom_path = os.path.join(inputs_dir, "geometryGeo.h5")
    with h5py.File(geom_path, "w") as gm:
        for k, v in common_attrs.items():
            gm.attrs[k] = v
        gm.attrs["FILE_TYPE"] = "geometry"
        gm.create_dataset("height", data=fetch_dem_for_grid(rows, cols, epsg, x_first, y_first, dx, dy), compression="gzip")
        gm.create_dataset("incidenceAngle", data=np.full((rows, cols), INCIDENCE_ANGLE_DEG, dtype="float32"), compression="gzip")
        gm.create_dataset("azimuthAngle", data=np.full((rows, cols), -102.0, dtype="float32"), compression="gzip")
        gm.create_dataset("slantRangeDistance", data=np.full((rows, cols), 935342.0, dtype="float32"), compression="gzip")
        gm.create_dataset("shadowMask", data=np.zeros((rows, cols), dtype="bool"), compression="gzip")

    # Write MintPy configuration file
    cfg_path = os.path.join(work_dir, "smallbaselineApp.cfg")
    with open(cfg_path, "w") as cf:
        cf.write("mintpy.load.processor        = isce\n")
        cf.write("mintpy.networkInversion.weightFunc = var\n")
        cf.write("mintpy.networkInversion.minTempCoh = 0.45\nmintpy.reference.minCoherence       = 0.65\n")
        cf.write("mintpy.troposphericDelay.method    = no\n")
        cf.write("mintpy.topographicResidual         = no\n")
        cf.write("mintpy.deramp                      = quadratic\n")

    return cfg_path, epsg, x_first, y_first, dx, dy


def export_velocity_geotiff(work_dir, epsg, x_first, y_first, dx, dy):
    vel_h5 = os.path.join(work_dir, "velocity.h5")
    if not os.path.exists(vel_h5):
        raise FileNotFoundError(f"MintPy did not produce {vel_h5}")

    with h5py.File(vel_h5, "r") as vf:
        # Convert m/yr to mm/yr
        vel_mm_yr = (vf["velocity"][:] * 1000.0).astype(np.float32)

    tcoh_h5 = os.path.join(work_dir, "temporalCoherence.h5")
    if os.path.exists(tcoh_h5):
        with h5py.File(tcoh_h5, "r") as tf:
            tcoh = tf["temporalCoherence"][:]
        vel_mm_yr = np.where(tcoh >= 0.45, vel_mm_yr, np.nan)

    height, width = vel_mm_yr.shape
    transform = from_origin(x_first, y_first, dx, dy)
    out_tif = os.path.join(work_dir, "ASC_velocity_LOS_mm_yr.tif")

    with rasterio.open(
        out_tif,
        "w",
        driver="GTiff",
        height=height,
        width=width,
        count=1,
        dtype="float32",
        crs=f"EPSG:{epsg}",
        transform=transform,
        nodata=np.nan,
        compress="ZSTD",
        predictor=3,
    ) as dst:
        dst.write(vel_mm_yr, 1)

    print(f"\n[SUCCESS] Exported LOS Velocity GeoTIFF: {out_tif}")


def deduplicate_chips(chip_list):
    best = {}
    for p in chip_list:
        bn = os.path.basename(p)
        d = bn.split("_").pop(0)
        with h5py.File(p, "r") as f:
            slc = f["slc"][:]
            cnt = int(np.count_nonzero(np.isfinite(slc) & (np.abs(slc) > 0)))
        if "_DHDH_M_" in bn:
            cnt += 10000000
        if d not in best or cnt > best[d]["cnt"]:
            best[d] = {"cnt": cnt, "path": p}
    return [best[d]["path"] for d in sorted(best)]



def select_best_track_chips(direction_prefix):
    best_bw, best_files = "_2005_", []
    for d in sorted(glob.glob(os.path.join("outputs", "chips", f"{direction_prefix}_track_*"))):
        for bw in ("_4005_", "_2005_"):
            files = deduplicate_chips(sorted(glob.glob(os.path.join(d, f"*{bw}*_chip.h5"))))
            if len(files) > len(best_files):
                best_bw, best_files = bw, files
    print(f"[AUTO-SELECT] {direction_prefix}: {len(best_files)} unique dates using {best_bw} bandwidth")
    return best_files



def fetch_dem_for_grid(rows, cols, epsg, x_first, y_first, dx, dy_abs):
    import json
    from rasterio.transform import from_origin
    from rasterio.warp import reproject, Resampling
    from dem_stitcher import stitch_dem
    with open("config_site.json", "r") as cf:
        bbox = json.load(cf)["bbox_wgs84"]
    pad_bbox = [bbox[0] - 0.02, bbox[1] - 0.02, bbox[2] + 0.02, bbox[3] + 0.02]
    dem_wgs84, dem_prof = stitch_dem(
        bounds=pad_bbox,
        dem_name="glo_30",
        dst_ellipsoidal_height=False,
        dst_area_or_point="Area",
    )
    dem_utm = np.zeros((rows, cols), dtype=np.float32)
    reproject(
        source=dem_wgs84,
        destination=dem_utm,
        src_transform=dem_prof["transform"],
        src_crs=dem_prof["crs"],
        dst_transform=from_origin(x_first, y_first, dx, dy_abs),
        dst_crs=f"EPSG:{epsg}",
        resampling=Resampling.bilinear,
        src_nodata=dem_prof.get("nodata", np.nan),
        dst_nodata=0.0,
    )
    return np.nan_to_num(dem_utm, nan=0.0).astype(np.float32)


def main():
    track_dir = sorted(glob.glob(os.path.join("outputs", "chips", "ASCENDING_track_*")), key=lambda d: len(glob.glob(os.path.join(d, "*_2005_*_chip.h5"))), reverse=True).pop(0)
    work_dir = os.path.join("outputs", "mintpy_ASC")
    os.makedirs(work_dir, exist_ok=True)

    cfg_path, epsg, x_first, y_first, dx, dy = build_mintpy_inputs(track_dir, work_dir)

    print("\nRunning MintPy smallbaselineApp.py...")
    subprocess.run(
        ["smallbaselineApp.py", os.path.abspath(cfg_path), "--start", "modify_network", "--end", "velocity"],
        cwd=work_dir,
        check=True,
    )

    export_velocity_geotiff(work_dir, epsg, x_first, y_first, dx, dy)


if __name__ == "__main__":
    main()
