import os, glob, json, subprocess
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np, h5py, snaphu, rasterio
from rasterio.transform import from_origin
from rasterio.warp import reproject, Resampling
from pyproj import Transformer
from scipy.ndimage import uniform_filter
from tqdm import tqdm

LOOKS_Y, LOOKS_X, COH_THRESH, NUM_WORKERS = 2, 1, 0.20, 4
WAVELENGTH_M, INC_DEG = 0.2384035, 37.0

def multilook(arr, ly=LOOKS_Y, lx=LOOKS_X):
    h, w = arr.shape
    nh, nw = h // ly, w // lx
    with np.errstate(invalid="ignore"):
        return np.nanmean(arr[:nh * ly, :nw * lx].reshape(nh, ly, nw, lx), axis=(1, 3))

def deduplicate_chips(track_dir):
    all_c = sorted(glob.glob(os.path.join(track_dir, "*_chip.h5")))
    c40 = [p for p in all_c if "_4005_" in os.path.basename(p)]
    c20 = [p for p in all_c if "_2005_" in os.path.basename(p)]
    chips = c40 if len({os.path.basename(p).split("_").pop(0) for p in c40}) >= len({os.path.basename(p).split("_").pop(0) for p in c20}) else c20
    best = {}
    for p in chips:
        d = os.path.basename(p).split("_").pop(0)
        with h5py.File(p, "r") as f:
            cnt = int(np.count_nonzero(np.isfinite(f["slc"][:]) & (np.abs(f["slc"][:]) > 0)))
        if d not in best or cnt > best[d]["cnt"]:
            best[d] = {"cnt": cnt, "path": p}
    return [best[d]["path"] for d in sorted(best)]

def process_pair_worker(task):
    d1, d2, f_ref, f_sec, out_h5, ly, lx = task
    if os.path.exists(out_h5):
        return f"{d1}_{d2}"
    with h5py.File(f_ref, "r") as f1, h5py.File(f_sec, "r") as f2:
        s1, s2 = f1["slc"][:], f2["slc"][:]
    s1 = np.where(np.abs(s1) == 0, np.nan + 1j * np.nan, s1)
    s2 = np.where(np.abs(s2) == 0, np.nan + 1j * np.nan, s2)
    ifg, p1, p2 = multilook(s1 * np.conj(s2), ly, lx), multilook(np.abs(s1)**2, ly, lx), multilook(np.abs(s2)**2, ly, lx)
    valid = np.isfinite(ifg) & (p1 > 0) & (p2 > 0)
    iz, p1z, p2z = np.where(valid, ifg, 0j), np.where(valid, p1, 0.0), np.where(valid, p2, 0.0)
    den = np.sqrt(uniform_filter(p1z, 5) * uniform_filter(p2z, 5)) + 1e-12
    coh = np.where(valid, np.clip(np.hypot(uniform_filter(iz.real, 5), uniform_filter(iz.imag, 5)) / den, 0, 1), 0)
    wrp = np.angle(uniform_filter(iz.real, 3) + 1j * uniform_filter(iz.imag, 3))
    msk = (~valid) | (coh < COH_THRESH)
    unw, cc = snaphu.unwrap(np.where(msk, 0j, np.exp(1j * wrp)).astype(np.complex64), np.where(msk, 0.001, coh).astype(np.float32), nlooks=ly*lx, cost="defo", init="mcf")
    with h5py.File(out_h5, "w") as out:
        out.create_dataset("unwrapPhase", data=np.where(msk, 0.0, unw).astype(np.float32), compression="gzip")
        out.create_dataset("coherence", data=np.where(valid, coh, 0.0).astype(np.float32), compression="gzip")
        out.create_dataset("connectComponent", data=np.where(msk, 0, cc).astype(np.int16), compression="gzip")
    return f"{d1}_{d2}"

def prepare_desc_stack(track_dir, work_dir):
    chips = deduplicate_chips(track_dir)
    f0_path = chips.pop(0)
    chips.insert(0, f0_path)
    with h5py.File(f0_path, "r") as f0:
        xr, yr, epsg = f0["xCoordinates"][:], f0["yCoordinates"][:], int(f0.attrs["epsg"])
        dxr, dyr, (rh, rw) = float(f0.attrs["dx_m"]), float(f0.attrs["dy_m"]), f0["slc"].shape
    LOOKS_X = 2 if dxr <= 6.0 else 1
    LOOKS_Y = 2
    LOOKS_X = 2 if dxr <= 6.0 else 1
    LOOKS_Y = 2
    rows, cols, dx, dy = rh // LOOKS_Y, rw // LOOKS_X, dxr * LOOKS_X, dyr * LOOKS_Y
    xf, yf = float(xr.item(0)) - dxr / 2.0, float(yr.item(0)) + dyr / 2.0
    os.makedirs(os.path.join(work_dir, "pairs"), exist_ok=True)
    os.makedirs(os.path.join(work_dir, "inputs"), exist_ok=True)
    tasks = []
    for i in range(len(chips)):
        for step in (1, 2):
            if i + step < len(chips):
                r_p = chips.pop(i); chips.insert(i, r_p)
                s_p = chips.pop(i + step); chips.insert(i + step, s_p)
                d1, d2 = os.path.basename(r_p).split("_").pop(0), os.path.basename(s_p).split("_").pop(0)
                tasks.append((d1, d2, r_p, s_p, os.path.join(work_dir, "pairs", f"{d1}_{d2}.h5"), LOOKS_Y, LOOKS_X))
    with ProcessPoolExecutor(max_workers=NUM_WORKERS) as pool:
        for fut in tqdm(as_completed([pool.submit(process_pair_worker, t) for t in tasks]), total=len(tasks), desc="DESC Unwrap"):
            fut.result()
    return tasks, rows, cols, epsg, xf, yf, dx, dy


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


def write_desc_mintpy_inputs(work_dir, tasks, rows, cols, epsg, xf, yf, dx, dy):
    n = len(tasks)
    attrs = {"WAVELENGTH": str(WAVELENGTH_M), "ALOOKS": str(LOOKS_Y), "RLOOKS": str(LOOKS_X), "EARTH_RADIUS": "6378137.0", "HEIGHT": "747000.0", "HEADING": "-168.0", "ORBIT_DIRECTION": "DESCENDING", "PLATFORM": "NISAR", "PROCESSOR": "isce", "EPSG": str(epsg), "X_FIRST": str(xf), "Y_FIRST": str(yf), "X_STEP": str(dx), "Y_STEP": str(-dy), "X_UNIT": "meters", "Y_UNIT": "meters", "WIDTH": str(cols), "LENGTH": str(rows), "FILE_LENGTH": str(rows), "FILE_TYPE": "ifgramStack", "UNIT": "radian"}
    with h5py.File(os.path.join(work_dir, "inputs", "ifgramStack.h5"), "w") as st:
        for k, v in attrs.items(): st.attrs[k] = v
        du = st.create_dataset("unwrapPhase", (n, rows, cols), "float32", compression="gzip")
        dc = st.create_dataset("coherence", (n, rows, cols), "float32", compression="gzip")
        dcc = st.create_dataset("connectComponent", (n, rows, cols), "int16", compression="gzip")
        st.create_dataset("date", data=np.array([[d1.encode(), d2.encode()] for d1, d2, _, _, _, _, _ in tasks], dtype="S8"))
        st.create_dataset("bperp", data=np.zeros(n, "float32"))
        st.create_dataset("dropIfgram", data=np.ones(n, "bool"))
        for idx, (_, _, _, _, pp, _, _) in enumerate(tasks):
            with h5py.File(pp, "r") as pf: du[idx], dc[idx], dcc[idx] = pf["unwrapPhase"][:], pf["coherence"][:], pf["connectComponent"][:]
    with h5py.File(os.path.join(work_dir, "inputs", "geometryGeo.h5"), "w") as gm:
        for k, v in attrs.items(): gm.attrs[k] = v
        gm.attrs["FILE_TYPE"] = "geometry"
        gm.create_dataset("height", data=fetch_dem_for_grid(rows, cols, epsg, xf, yf, dx, dy), compression="gzip")
        gm.create_dataset("incidenceAngle", data=np.full((rows, cols), INC_DEG, "float32"), compression="gzip")
        gm.create_dataset("azimuthAngle", data=np.full((rows, cols), 102.0, "float32"), compression="gzip")
        gm.create_dataset("slantRangeDistance", data=np.full((rows, cols), 935342.0, dtype="float32"), compression="gzip")
        gm.create_dataset("shadowMask", data=np.zeros((rows, cols), "bool"), compression="gzip")
    cfg = os.path.join(work_dir, "smallbaselineApp.cfg")
    with open(cfg, "w") as cf: cf.write("mintpy.load.processor = isce\nmintpy.reference.minCoherence = 0.65\nmintpy.reference.maskFile = no\n")
    subprocess.run(["smallbaselineApp.py", os.path.abspath(cfg), "--start", "modify_network", "--end", "reference_point"], cwd=work_dir, check=True)

def align_and_decompose(asc_dir, desc_dir, out_dir):
    with h5py.File(os.path.join(asc_dir, "avgSpatialCoh.h5"), "r") as fa:
        ca, epsg, xa, ya, dxa, dya = fa["coherence"][:], int(fa.attrs["EPSG"]), float(fa.attrs["X_FIRST"]), float(fa.attrs["Y_FIRST"]), float(fa.attrs["X_STEP"]), float(fa.attrs["Y_STEP"])
    with h5py.File(os.path.join(desc_dir, "avgSpatialCoh.h5"), "r") as fd:
        cd, epsg_d, xd, yd, dxd, dyd = fd["coherence"][:], int(fd.attrs["EPSG"]), float(fd.attrs["X_FIRST"]), float(fd.attrs["Y_FIRST"]), float(fd.attrs["X_STEP"]), float(fd.attrs["Y_STEP"])
    cd_al = np.zeros_like(ca, "float32")
    reproject(cd, cd_al, src_transform=from_origin(xd, yd, dxd, abs(dyd)), src_crs=f"EPSG:{epsg_d}", dst_transform=from_origin(xa, ya, dxa, abs(dya)), dst_crs=f"EPSG:{epsg}", resampling=Resampling.bilinear)
    jc = np.sqrt(np.clip(ca, 0, 1) * np.clip(cd_al, 0, 1))
    jc = np.where((ca > 0.65) & (cd_al > 0.65), jc, 0.0)
    _, ncols = jc.shape
    r, c = divmod(int(np.argmax(jc)), ncols)
    ux, uy = xa + (c + 0.5) * dxa, ya + (r + 0.5) * dya
    lon, lat = Transformer.from_crs(f"EPSG:{epsg}", "EPSG:4326", always_xy=True).transform(ux, uy)
    print(f"[SHARED DATUM] Lat: {lat:.6f}, Lon: {lon:.6f}")
    tifs = []
    for wdir, name in [(asc_dir, "ASC_velocity_LOS_mm_yr.tif"), (desc_dir, "DESC_velocity_LOS_mm_yr.tif")]:
        cfg = os.path.join(wdir, "smallbaselineApp.cfg")
        if os.path.exists(os.path.join(wdir, "inputs", "smallbaselineApp.cfg")): os.remove(os.path.join(wdir, "inputs", "smallbaselineApp.cfg"))
        with open(cfg, "w") as cf: cf.write(f"mintpy.load.processor = isce\nmintpy.compute.cluster = local\nmintpy.compute.numWorker = {NUM_WORKERS}\nmintpy.reference.yx = {r}, {c}\nmintpy.reference.minCoherence = 0.65\nmintpy.reference.maskFile = no\n")
    subprocess.run(["smallbaselineApp.py", os.path.abspath(cfg), "--start", "modify_network", "--end", "reference_point"], cwd=work_dir, check=True)

def align_and_decompose(asc_dir, desc_dir, out_dir):
    with h5py.File(os.path.join(asc_dir, "avgSpatialCoh.h5"), "r") as fa:
        ca, epsg, xa, ya, dxa, dya = fa["coherence"][:], int(fa.attrs["EPSG"]), float(fa.attrs["X_FIRST"]), float(fa.attrs["Y_FIRST"]), float(fa.attrs["X_STEP"]), float(fa.attrs["Y_STEP"])
    with h5py.File(os.path.join(desc_dir, "avgSpatialCoh.h5"), "r") as fd:
        cd, epsg_d, xd, yd, dxd, dyd = fd["coherence"][:], int(fd.attrs["EPSG"]), float(fd.attrs["X_FIRST"]), float(fd.attrs["Y_FIRST"]), float(fd.attrs["X_STEP"]), float(fd.attrs["Y_STEP"])
    cd_al = np.zeros_like(ca, "float32")
    reproject(cd, cd_al, src_transform=from_origin(xd, yd, dxd, abs(dyd)), src_crs=f"EPSG:{epsg_d}", dst_transform=from_origin(xa, ya, dxa, abs(dya)), dst_crs=f"EPSG:{epsg}", resampling=Resampling.bilinear)
    jc = np.sqrt(np.clip(ca, 0, 1) * np.clip(cd_al, 0, 1))
    jc = np.where((ca > 0.65) & (cd_al > 0.65), jc, 0.0)
    _, ncols = jc.shape
    r, c = divmod(int(np.argmax(jc)), ncols)
    ux, uy = xa + (c + 0.5) * dxa, ya + (r + 0.5) * dya
    lon, lat = Transformer.from_crs(f"EPSG:{epsg}", "EPSG:4326", always_xy=True).transform(ux, uy)
    print(f"[SHARED DATUM] Lat: {lat:.6f}, Lon: {lon:.6f}")
    tifs = []
    for wdir, name in [(asc_dir, "ASC_velocity_LOS_mm_yr.tif"), (desc_dir, "DESC_velocity_LOS_mm_yr.tif")]:
        cfg = os.path.join(wdir, "smallbaselineApp.cfg")
        if os.path.exists(os.path.join(wdir, "inputs", "smallbaselineApp.cfg")): os.remove(os.path.join(wdir, "inputs", "smallbaselineApp.cfg"))
        with open(cfg, "w") as cf: cf.write(f"mintpy.load.processor = isce\nmintpy.compute.cluster = local\nmintpy.compute.numWorker = {NUM_WORKERS}\nmintpy.reference.yx = {r}, {c}\nmintpy.reference.minCoherence = 0.65\nmintpy.reference.maskFile = no\nmintpy.networkInversion.weightFunc = var\nmintpy.networkInversion.minTempCoh = 0.45\nmintpy.troposphericDelay.method = no\nmintpy.topographicResidual = yes\nmintpy.deramp = quadratic\n")
        subprocess.run(["smallbaselineApp.py", os.path.abspath(cfg), "--start", "reference_point", "--end", "velocity"], cwd=wdir, check=True)
        with h5py.File(os.path.join(wdir, "velocity.h5"), "r") as vf, h5py.File(os.path.join(wdir, "temporalCoherence.h5"), "r") as tf:
            vel = np.where(tf["temporalCoherence"][:] >= 0.45, vf["velocity"][:] * 1000.0, np.nan).astype(np.float32)
            w_epsg = int(vf.attrs["EPSG"])
            tr = from_origin(float(vf.attrs["X_FIRST"]), float(vf.attrs["Y_FIRST"]), float(vf.attrs["X_STEP"]), abs(float(vf.attrs["Y_STEP"])))
        out_p = os.path.join(wdir, name); rows, cols = vel.shape
        with rasterio.open(out_p, "w", driver="GTiff", height=rows, width=cols, count=1, dtype="float32", crs=f"EPSG:{w_epsg}", transform=tr, nodata=np.nan, compress="ZSTD", predictor=3) as dst: dst.write(vel, 1)
        tifs.append(out_p)
    asc_tif, desc_tif = tifs.pop(0), tifs.pop(0)
    os.makedirs(out_dir, exist_ok=True)
    with rasterio.open(asc_tif) as sa: va, prof, dtr, dcrs = sa.read(1), sa.profile.copy(), sa.transform, sa.crs
    vd_al = np.full_like(va, np.nan, "float32")
    with rasterio.open(desc_tif) as sd: reproject(rasterio.band(sd, 1), vd_al, src_transform=sd.transform, src_crs=sd.crs, dst_transform=dtr, dst_crs=dcrs, resampling=Resampling.bilinear, src_nodata=np.nan, dst_nodata=np.nan)
    th = np.deg2rad(INC_DEG)
    A_inv = np.linalg.inv(np.array([[np.cos(th), np.sin(th)*np.cos(np.deg2rad(-12.0))], [np.cos(th), np.sin(th)*np.cos(np.deg2rad(-168.0))]], dtype=np.float64))
    vv = np.where(np.abs(A_inv.item(0)*va + A_inv.item(1)*vd_al) <= 200, A_inv.item(0)*va + A_inv.item(1)*vd_al, np.nan).astype(np.float32)
    ve = np.where(np.abs(A_inv.item(2)*va + A_inv.item(3)*vd_al) <= 200, A_inv.item(2)*va + A_inv.item(3)*vd_al, np.nan).astype(np.float32)
    for p, a in [(os.path.join(out_dir, "velocity_Vertical_mm_yr.tif"), vv), (os.path.join(out_dir, "velocity_EastWest_mm_yr.tif"), ve)]:
        with rasterio.open(p, "w", **prof) as dst: dst.write(a, 1)
    print("[SUCCESS] Datum-Aligned 2D Decomposition Complete!")

if __name__ == "__main__":
    asc_d, desc_d, out_d = os.path.join("outputs", "mintpy_ASC"), os.path.join("outputs", "mintpy_DESC"), os.path.join("outputs", "final_2d")
    os.makedirs(desc_d, exist_ok=True)
    args = prepare_desc_stack(sorted(glob.glob(os.path.join("outputs", "chips", "DESCENDING_track_*")), key=lambda d: len(glob.glob(os.path.join(d, "*_chip.h5"))), reverse=True).pop(0), desc_d)
    write_desc_mintpy_inputs(desc_d, *args)
    align_and_decompose(asc_d, desc_d, out_d)
