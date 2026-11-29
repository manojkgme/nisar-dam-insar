# Attribution:
# - dem_stitcher (Apache-2.0, NASA JPL): https://github.com
# - PyVista (MIT): https://github.com
# - Trimesh (MIT): https://github.com
# - Rasterio / Matplotlib / NumPy (BSD-3-Clause / PSF)

import os
import json
import numpy as np
import rasterio
from rasterio.warp import reproject, Resampling
from dem_stitcher import stitch_dem
import matplotlib
import matplotlib.colors as mcolors
import pyvista as pv

VERT_EXAGGERATION = 3.0   # Exaggerate subtle embankments/dams (use 1.5 for steep mountains)
CLAMP_MM_YR = 30.0        # Colorbar clamp (+/- 30 mm/yr)


def fetch_aligned_dem(bbox_wgs84, ref_profile):
    """Downloads Copernicus GLO-30 DEM and reprojects onto the InSAR UTM grid."""
    print("Fetching Copernicus GLO-30 DEM via dem_stitcher...")
    dem_wgs84, dem_prof = stitch_dem(
        bounds=bbox_wgs84,
        dem_name="glo_30",
        dst_ellipsoidal_height=False,
        dst_area_or_point="Area",
    )
    h, w = ref_profile["height"], ref_profile["width"]
    dem_utm = np.zeros((h, w), dtype=np.float32)
    reproject(
        source=dem_wgs84,
        destination=dem_utm,
        src_transform=dem_prof["transform"],
        src_crs=dem_prof["crs"],
        dst_transform=ref_profile["transform"],
        dst_crs=ref_profile["crs"],
        resampling=Resampling.bilinear,
        src_nodata=dem_prof.get("nodata", np.nan),
        dst_nodata=0.0,
    )
    return np.nan_to_num(dem_utm, nan=0.0)


def build_and_export_3d(vel_tif, dem_utm, profile, out_dir, site_name):
    os.makedirs(out_dir, exist_ok=True)
    with rasterio.open(vel_tif) as src:
        vel = src.read(1)
        tr = src.transform

    h, w = vel.shape
    cols, rows = np.meshgrid(np.arange(w, dtype=np.float64), np.arange(h, dtype=np.float64))
    xs = tr.c + (cols + 0.5) * tr.a
    ys = tr.f + (rows + 0.5) * tr.e

    # Center local 3D coordinates around (0, 0) in meters for clean CAD/WebGL rendering
    x_local = (xs - np.mean(xs)).astype(np.float32)
    y_local = (ys - np.mean(ys)).astype(np.float32)
    z_local = ((dem_utm - np.nanmin(dem_utm)) * VERT_EXAGGERATION).astype(np.float32)

    grid = pv.StructuredGrid(x_local, y_local, z_local)
    mesh = grid.extract_surface(algorithm="dataset_surface").triangulate()

    vel_flat = vel.ravel(order="F")
    norm = mcolors.Normalize(vmin=-CLAMP_MM_YR, vmax=CLAMP_MM_YR, clip=True)
    cmap = matplotlib.colormaps["RdYlBu"]

    rgba = (cmap(norm(np.nan_to_num(vel_flat, nan=0.0))) * 255).astype(np.uint8)
    # Render water / incoherent NoData pixels in neutral slate gray
    nan_mask = ~np.isfinite(vel_flat)
    rgba[nan_mask] = [55, 65, 81, 255]

    mesh.point_data["RGBA"] = rgba
    mesh.point_data["Velocity_mm_yr"] = np.nan_to_num(vel_flat, nan=0.0).astype(np.float32)

    glb_path = os.path.join(out_dir, f"{site_name}_3d_vertical.glb")
    pl = pv.Plotter(off_screen=True)
    pl.add_mesh(mesh, scalars="RGBA", rgba=True, smooth_shading=True)
    pl.export_gltf(glb_path)

    png_path = os.path.join(out_dir, f"{site_name}_3d_preview.png")
    pl_img = pv.Plotter(off_screen=True, window_size=[1400, 900])
    pl_img.set_background("#0f172a")
    pl_img.add_mesh(
        mesh,
        scalars="Velocity_mm_yr",
        cmap="RdYlBu",
        clim=[-CLAMP_MM_YR, CLAMP_MM_YR],
        scalar_bar_args={"title": "Vertical Velocity (mm/yr)", "color": "white"},
    )
    pl_img.view_isometric()
    pl_img.screenshot(png_path)
    pl_img.close()

    print(f"[SUCCESS] Exported 3D Mesh   : {glb_path}")
    print(f"[SUCCESS] Exported 3D Preview: {png_path}")


if __name__ == "__main__":
    with open("config_site.json", "r") as f:
        cfg = json.load(f)

    vel_tif = os.path.join("outputs", "final_2d", "velocity_Vertical_mm_yr.tif")
    if not os.path.exists(vel_tif):
        raise FileNotFoundError(f"Missing {vel_tif}. Run 05_desc_and_2d_decompose.py first.")

    with rasterio.open(vel_tif) as src:
        prof = src.profile.copy()

    dem_utm = fetch_aligned_dem(cfg["bbox_wgs84"], prof)
    build_and_export_3d(vel_tif, dem_utm, prof, os.path.join("outputs", "final_3d"), cfg["site_name"])
