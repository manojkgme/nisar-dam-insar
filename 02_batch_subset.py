# Attribution:
# - earthaccess (MIT, NSIDC): https://github.com
# - h5py (BSD-3-Clause): https://github.com
# - rasterio / pyproj (BSD-3-Clause / MIT)

import os
import json
import numpy as np
import h5py
import earthaccess
import rasterio
from rasterio.transform import from_origin
from pyproj import Transformer


def subset_nisar_gslc(granule_feature, cfg, fs):
    props = granule_feature["properties"]
    target_url = props["url"]
    scene_name = props["sceneName"]
    acq_date = props["startTime"][:10].replace("-", "")
    direction = props.get("flightDirection", "UNKNOWN")
    track = f"track_{int(props.get('pathNumber', 0)):03d}"
    pol = cfg["polarization"]

    track_dir = os.path.join("outputs", "chips", f"{direction}_{track}")
    os.makedirs(track_dir, exist_ok=True)

    chip_h5_path = os.path.join(track_dir, f"{acq_date}_{scene_name}_chip.h5")
    tif_path = os.path.join(track_dir, f"{acq_date}_{scene_name}_amp_dB.tif")

    if os.path.exists(chip_h5_path):
        print(f"[SKIP] Already exists: {chip_h5_path}")
        return

    print(f"[STREAMING] {acq_date} | {direction} {track} | {scene_name}")

    with fs.open(target_url, "rb") as remote_file:
        with h5py.File(remote_file, "r") as h5:
            grid_path = "/science/LSAR/GSLC/grids/frequencyA"
            available_keys = list(h5[grid_path].keys())

            if pol not in available_keys:
                print(f"  [WARN] Polarization '{pol}' not found in {available_keys}. Skipping.")
                return

            # 1. Read coordinate vectors and projection EPSG
            x_coords = h5[f"{grid_path}/xCoordinates"][:]
            y_coords = h5[f"{grid_path}/yCoordinates"][:]
            epsg = int(h5[f"{grid_path}/projection"][()])

            # 2. Convert WGS84 bbox to native UTM coordinates
            transformer = Transformer.from_crs("EPSG:4326", f"EPSG:{epsg}", always_xy=True)
            min_lon, min_lat, max_lon, max_lat = cfg["bbox_wgs84"]
            xmin, ymin = transformer.transform(min_lon, min_lat)
            xmax, ymax = transformer.transform(max_lon, max_lat)

            # 3. Extract 1D index arrays covering the bbox
            x_idx = np.where((x_coords >= xmin) & (x_coords <= xmax))[0]
            y_idx = np.where((y_coords >= ymin) & (y_coords <= ymax))[0]

            if len(x_idx) == 0 or len(y_idx) == 0:
                print("  [WARN] Bounding box does not overlap this granule. Skipping.")
                return

            x0, x1 = int(x_idx.min()), int(x_idx.max()) + 1
            y0, y1 = int(y_idx.min()), int(y_idx.max()) + 1

            # 4. Byte-range stream ONLY the cropped complex64 SLC slice
            slc_chip = h5[f"{grid_path}/{pol}"][y0:y1, x0:x1].astype(np.complex64)
            sub_x = x_coords[x0:x1]
            sub_y = y_coords[y0:y1]

            dx = float(abs(sub_x[1] - sub_x[0]))
            dy = float(abs(sub_y[1] - sub_y[0]))

            # 5. Save compressed HDF5 chip
            with h5py.File(chip_h5_path, "w") as out_h5:
                out_h5.create_dataset("slc", data=slc_chip, compression="gzip", compression_opts=4)
                out_h5.create_dataset("xCoordinates", data=sub_x)
                out_h5.create_dataset("yCoordinates", data=sub_y)
                out_h5.attrs["epsg"] = epsg
                out_h5.attrs["dx_m"] = dx
                out_h5.attrs["dy_m"] = dy
                out_h5.attrs["acquisition_date"] = acq_date
                out_h5.attrs["flight_direction"] = direction
                out_h5.attrs["track_number"] = int(props.get("pathNumber", 0))
                out_h5.attrs["polarization"] = pol
                out_h5.attrs["scene_name"] = scene_name

            # 6. Export ZSTD-compressed log-amplitude GeoTIFF for QGIS check
            transform = from_origin(float(sub_x[0]) - dx / 2.0, float(sub_y[0]) + dy / 2.0, dx, dy)
            amp_db = (20.0 * np.log10(np.abs(slc_chip) + 1e-6)).astype(np.float32)

            with rasterio.open(
                tif_path,
                "w",
                driver="GTiff",
                height=amp_db.shape[0],
                width=amp_db.shape[1],
                count=1,
                dtype="float32",
                crs=f"EPSG:{epsg}",
                transform=transform,
                compress="ZSTD",
                predictor=3,
            ) as dst:
                dst.write(amp_db, 1)

            size_mb = os.path.getsize(chip_h5_path) / (1024 * 1024)
            print(f"  [SAVED] EPSG:{epsg} | Shape: {slc_chip.shape} | Spacing: {dx:.1f}m x {dy:.1f}m | Size: {size_mb:.1f} MB")


def main():
    with open("config_site.json", "r") as f:
        cfg = json.load(f)

    search_file = os.path.join("outputs", "search_results.json")
    if not os.path.exists(search_file):
        raise FileNotFoundError("Run 01_search.py first to generate outputs/search_results.json.")

    with open(search_file, "r") as f:
        granules = json.load(f)

    print(f"Loaded {len(granules)} granules for '{cfg['site_name']}'. Authenticating...")
    earthaccess.login()
    fs = earthaccess.get_fsspec_https_session()

    for g in granules:
        try:
            subset_nisar_gslc(g, cfg, fs)
        except Exception as e:
            print(f"  [ERROR] Failed on {g['properties'].get('sceneName')}: {e}")


if __name__ == "__main__":
    main()
