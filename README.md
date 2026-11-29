# Technical & User Manual: NISAR L-Band InSAR Dam & Embankment Stability Pipeline

**Version:** 2.4 (Global 40MHz, Cross-UTM & DEM-Corrected Edition)  
**Target Sensors:** NASA-ISRO Synthetic Aperture Radar (NISAR) L-Band (24 cm Wavelength, 12-Day Repeat)  
**Primary Stack:** Python 3.11, `asf_search`, `earthaccess`, `h5py`, `snaphu-py`, `MintPy`, `PyAPS`, `Rasterio`, `SciPy`

---

## Table of Contents
1. [System Overview & Radar Fundamentals](#1-system-overview--radar-fundamentals)
2. [Environment & Infrastructure Provisioning (Linux)](#2-environment--infrastructure-provisioning-linux)
3. [Bandwidth & Storage Optimization Architecture](#3-bandwidth--storage-optimization-architecture)
4. [Step-by-Step Pipeline Execution & Code Reference](#4-step-by-step-pipeline-execution--code-reference)
5. [QGIS Verification & Symbology Guidelines](#5-qgis-verification--symbology-guidelines)
6. [Regional Adaptation Profiles (Coastal Mountains vs. Tropical Estuaries)](#6-regional-adaptation-profiles)
7. [3D Terrain & Deformation Visualization Workflow](#7-3d-terrain--deformation-visualization-workflow)
8. [Scaling to a Site-Agnostic Web Application](#8-scaling-to-a-site-agnostic-web-application)
9. [Troubleshooting & Field Lessons Learned](#9-troubleshooting--field-lessons-learned)
10. [Third-Party Software Attribution & License Compliance](#10-third-party-software-attribution--license-compliance)

---

## 1. System Overview & Radar Fundamentals

### 1.1 Why NISAR L-Band for Dam & Embankment Stability?
The NASA-ISRO Synthetic Aperture Radar (NISAR) mission acquires global L-band (~24 cm wavelength, 1.2575 GHz) imagery on an exact **12-day repeat orbit** across a ~240 km swath. Compared to shorter-wavelength C-band sensors (such as Sentinel-1, ~5.6 cm), L-band radar penetrates dense forest canopies, coastal mangroves, and grassy embankment slopes while preserving interferometric phase coherence. This enables millimeter-scale tracking of structural settlement, slope creep, and consolidation without installing ground reflectors.

### 1.2 NISAR Processing Levels & Product Hierarchy
| Product | Level | Coordinate System | Content | Role in Pipeline |
| :--- | :--- | :--- | :--- | :--- |
| **RRSD** | Level 0 | Raw Telemetry | Unfocused digital radar echoes & orbit packets | **Excluded** (raw sensor calibration only) |
| **RSLC** | Level 1 | Slant-Range / Azimuth | Focused complex image (amplitude + phase) | Custom terrain geocoding with 1 m LiDAR DEMs |
| **GSLC** | Level 2 | Geocoded UTM Grid | Terrain-corrected complex image (amplitude + phase) | **Primary Input** for custom SBAS InSAR stacks |
| **GUNW** | Level 2 | Geocoded UTM Grid | Pre-computed 12-day unwrapped interferogram & coherence | Rapid post-event screening & cross-validation |
| **GCOV** | Level 2 | Geocoded UTM Grid | Terrain-flattened polarimetric backscatter power | Flood extent, reservoir level & land-cover mapping |
| **GOFF** | Level 2 | Geocoded UTM Grid | Pixel offset tracking (range & azimuth shifts in meters) | Rapid landslides (> 10 cm/12 days) & N–S motion |

### 1.3 Polarization Modes & Preview Thumbnails
* **`SHSH` (Single-Pol HH):** Transmits Horizontal, receives Horizontal (`HH`). Preview thumbnails in ASF Vertex render in **grayscale**.
* **`DHDH` (Dual-Pol HH + HV):** Transmits Horizontal, receives both `HH` and `HV`. ASF Vertex renders false-color RGB composites (`R=HH, G=HV, B=HH`), making flat concrete/water appear **purple/magenta** and dense vegetation appear **green**.
* **Bandwidth Compatibility Rule:** Granules containing `_2005_` in their filename share a 20 MHz `frequencyA` main band (`~10 m x 5 m` native grid spacing). `HH` layers from `SHSH` and `DHDH` scenes can be paired in interferograms whenever they share the identical `2005` bandwidth and UTM grid spacing.

---

## 2. Environment & Infrastructure Provisioning (Linux)

### 2.1 Installing Miniforge (`conda-forge`)
Core SAR libraries (`ISCE3`, `MintPy`, `GDAL`, `snaphu-py`) rely on compiled C++/Fortran binaries distributed via `conda-forge`. Native Linux is strongly recommended over Windows.

```bash
HOST="github.com"
PATH_PART="conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh"
wget "https://${HOST}/${PATH_PART}"

bash Miniforge3-Linux-x86_64.sh -b -p $HOME/miniforge3
$HOME/miniforge3/bin/conda init bash
source ~/.bashrc
```

### 2.2 Creating the `nisar-dam` Environment
```bash
mamba create -n nisar-dam -c conda-forge \
  python=3.11 \
  isce3 \
  mintpy \
  snaphu \
  asf_search \
  earthaccess \
  h5py \
  rasterio \
  shapely \
  pyproj \
  pyaps3 \
  scipy \
  tqdm \
  markdown \
  weasyprint \
  pyvista \
  trimesh \
  matplotlib \
  -y

conda activate nisar-dam
```

### 2.3 Verifying Installation & NASA Earthdata Credentials
1. Register for a free **NASA Earthdata Login** account at `https://urs.earthdata.nasa.gov/`.
2. Verify Python imports:
   ```bash
   python -c 'import isce3, mintpy, snaphu, asf_search, earthaccess; print("Ready")'
   ```
3. On the first run of `02_batch_subset.py`, `earthaccess.login()` prompts for your Earthdata username and password and caches a `~/.netrc` token for automated future runs.

---

## 3. Bandwidth & Storage Optimization Architecture

Full NISAR Level 2 GSLC granules span ~240 km × 240 km and consume **5–12 GB per acquisition**. To process multi-temporal stacks efficiently on local workstations or cloud workers, this pipeline applies five sequential size reductions (~95–99% total footprint reduction):

1. **HTTP Byte-Range Slicing (`earthaccess` + `h5py`):** Because NISAR HDF5 files are internally chunked, slicing `dataset[y0:y1, x0:x1]` fetches *only* the compressed byte ranges overlapping your dam's bounding box over HTTPS/S3.
2. **Single-Channel Extraction (`HH` Only):** Extracts only `/science/LSAR/GSLC/grids/frequencyA/HH`, skipping `HV` and `frequencyB`.
3. **Half-Precision Complex Storage (`complex64` + GZIP):** Converts cropped SLC chips to 8-byte `complex64` arrays compressed with GZIP level 4 (`~40–150 MB` per date).
4. **Spatial Multilooking (`6 × 3` Looks):** Block-averages `6` pixels North–South (~5 m) by `3` pixels East–West (~10 m) into **~30 m × 30 m square ground pixels**, reducing pixel count by **18×**, suppressing speckle noise, and accelerating `SNAPHU` unwrapping to ~20 seconds per pair.
5. **ZSTD Floating-Point GeoTIFF Compression:** Exports final rasters with `COMPRESS=ZSTD` and `PREDICTOR=3` (`~2–5 MB` per GeoTIFF).

---

## 4. Step-by-Step Pipeline Execution & Code Reference

### 4.1 Directory Layout
```text
NISAR_PR_PL/
├── config_site.json                # User AOI bounding box, date range, and polarization
├── 01_search.py                    # Phase 1: ASF metadata discovery
├── 02_batch_subset.py              # Phase 2: Byte-range HDF5 cropping & QGIS preview export
├── 03_make_ifg.py                  # Phase 3: Single-pair interferogram & SNAPHU verification
├── 04_stack_and_mintpy.py          # Phase 4: Ascending SBAS stack & MintPy velocity inversion
├── 05_desc_and_2d_decompose.py     # Phase 5: Descending stack & 2D Vertical/East-West decomposition
└── outputs/
    ├── search_results.json
    ├── chips/
    ├── ifg_test/
    ├── mintpy_ASC_T003/
    ├── mintpy_DESC_T140/
    ├── final_2d/
    └── final_3d/
```

### 4.2 Site Configuration (`config_site.json`)
```json
{
  "site_name": "new_amsterdam_guyana",
  "bbox_wgs84": [-57.6417, 6.1277, -57.3967, 6.438],
  "start_date": "2026-06-17",
  "end_date": "2026-11-28",
  "polarization": "HH"
}
```

#### Example B: Canadian Shield Tailings Containment Dams (Quirke TMA, Elliot Lake, ON)
```json
{
  "site_name": "QuirkeTMA",
  "bbox_wgs84": [-82.6951, 46.4971, -82.6459, 46.5103],
  "start_date": "2026-06-17",
  "end_date": "2026-11-28",
  "polarization": "HH"
}
```

#### Example C: Steep-Terrain Masonry Gravity Dam (Mullaperiyar Dam, Kerala, India)
```json
{
  "site_name": "mullai_periyar",
  "bbox_wgs84": [77.1412, 9.524, 77.1506, 9.5322],
  "start_date": "2026-06-17",
  "end_date": "2026-11-28",
  "polarization": "HH"
}
```

### 4.3 Phase 1: Granule Discovery (`01_search.py`)
Queries NASA's Alaska Satellite Facility (ASF) catalog for NISAR `GSLC` granules intersecting `bbox_wgs84` and saves metadata to `outputs/search_results.json`.
```bash
python 01_search.py
```

### 4.4 Phase 2: Cloud Streaming & Spatial Cropping (`02_batch_subset.py`)
Streams only the AOI slice from each remote granule, organizes chips into `outputs/chips/<DIRECTION>_track_<NNN>/`, and writes compressed HDF5 chips plus log-amplitude GeoTIFFs.
```bash
python 02_batch_subset.py
```

### 4.5 Phase 3: Single-Pair Unwrapping Verification (`03_make_ifg.py`)
Forms a 12-day interferogram from two same-track chips, applies `6 × 3` multilooking, estimates spatial coherence over a `5 × 5` window, masks low-coherence water bodies (`coherence < 0.20`), and unwraps phase in deformation mode (`cost="defo"`, `init="mcf"`) via `snaphu.unwrap`.
```bash
python 03_make_ifg.py
```

### 4.6 Phase 4: Ascending SBAS Stack & `MintPy` Inversion (`04_stack_and_mintpy.py`)
Pairs every acquisition `i` with `i+1` and `i+2` (`12-day` and `24-day` baselines), unwraps all pairs, assembles `MintPy`-compatible `inputs/ifgramStack.h5` and `inputs/geometryGeo.h5` (including required legacy header attributes `WIDTH`, `LENGTH`, and `FILE_LENGTH`), executes `smallbaselineApp.py`, and exports `ASC_T003_velocity_LOS_mm_yr.tif`.
```bash
python 04_stack_and_mintpy.py
```

### 4.7 Phase 5: Descending Track & 2D Decomposition (`05_desc_and_2d_decompose.py`)
Deduplicates multi-frame dates on the descending track (retaining the frame with the highest valid pixel count), runs `MintPy` inversion on the descending stack, reprojects the descending LOS velocity raster onto the ascending UTM grid, and solves the 2D viewing-geometry system:

```text
V_asc  = cos(theta_asc)  * V_Vertical + sin(theta_asc)  * cos(alpha_asc)  * V_EastWest
V_desc = cos(theta_desc) * V_Vertical + sin(theta_desc) * cos(alpha_desc) * V_EastWest
```

Outputs `outputs/final_2d/velocity_Vertical_mm_yr.tif` and `outputs/final_2d/velocity_EastWest_mm_yr.tif`.
```bash
python 05_desc_and_2d_decompose.py
```

---

### 4.8 Phase 6: 3D Terrain & Deformation Mesh Export (`06_export_3d_mesh.py`)

Fetches the Copernicus GLO-30 DEM via `dem_stitcher`, reprojects it onto the multilooked UTM grid, drapes the `-30` to `+30 mm/yr` Vertical velocity raster onto the 3D surface (`VERT_EXAGGERATION = 3.0`), and exports a CAD/WebGL-ready binary glTF 2.0 mesh (`outputs/final_3d/<site_name>_3d_vertical.glb`) plus an isometric PNG preview.

```bash
python 06_export_3d_mesh.py
```

---

## 5. QGIS Verification & Symbology Guidelines

| Output Layer | Recommended QGIS Color Ramp | Stretch / Min–Max Range | Expected Visual Signature |
| :--- | :--- | :--- | :--- |
| `*_amp_dB.tif` | Grayscale (`Black to White`) | Cumulative count cut `2% – 98%`; set `NoData = -120` | Bright linear returns on dam crests, sea walls, bridges, and buildings; dark water bodies. |
| `coherence.tif` | Viridis or Grayscale | `0.0` to `1.0` | `0.5 – 0.9` on concrete/embankments/roads; `< 0.2` on rivers, oceans, and flooded fields. |
| `unwrapped_phase_rad.tif` | Turbo or Spectral | Min / Max of valid pixels | Smooth continuous phase gradients across land; `NoData` (transparent) over water; zero `2π` tear lines. |
| `velocity_*_mm_yr.tif` | RdYlBu (Red = sinking, Blue = uplift) | **`-30` to `+30 mm/yr`** (manual clamp) | Clamping `±30 mm/yr` prevents isolated water-edge outlier pixels (`±1,500 mm/yr`) from washing out subtle structural settlement. |

---

## 6. Regional Adaptation Profiles

| Pipeline Parameter | Steep Coastal Mountains (e.g., Vancouver Island, BC) | Flat Tropical Coastal Plains (e.g., New Amsterdam, Guyana) |
| :--- | :--- | :--- |
| **Topographic DEM** | High-resolution LiDAR DEM (`LidarBC` 1 m) or Copernicus GLO-30 required to suppress steep slope residuals. | Copernicus GLO-30 (or flat reference surface) is sufficient due to minimal relief (`0–5 m`). |
| **Water Masking** | Static reservoir polygons (GeoBC Freshwater Atlas) + coherence threshold (`< 0.20`). | Dynamic per-pair coherence threshold (`< 0.20`) essential to mask tidal mudflats, estuaries, and seasonally flooded rice/cane polders. |
| **Atmospheric & Ionospheric Correction** | Enable `mintpy.troposphericDelay.method = pyaps` (ECMWF ERA5) to strip elevation-dependent mountain water vapor. | Enable `pyaps` (ERA5) + quadratic spatial deramping (`mintpy.deramp = quadratic`) + NISAR split-spectrum ionosphere layer to remove equatorial TEC and convective moisture gradients. |
| **Reference Point** | Exposed bedrock outcrop (`coherence > 0.85`) outside reservoir landslide slopes. | Rigid, deep-founded concrete structure in urban core (e.g., bridge abutment or masonry building with `coherence > 0.85`). |

---

## 7. 3D Terrain & Deformation Visualization Workflow

Because NISAR is a single-antenna repeat-pass radar sensor, the most accurate 3D engineering deliverable combines an external elevation surface with NISAR's 2D/3D displacement vectors:

1. **Base 3D Surface:** Load a 1 m LiDAR DEM (where available, e.g., LidarBC) or 30 m FABDEM/Copernicus GLO-30 DEM into QGIS.
2. **3D Draping (`Qgis2threejs` plugin):**
   * Set the DEM as the 3D terrain elevation source (vertical exaggeration `1.5× – 3.0×` for subtle embankments).
   * Drape `velocity_Vertical_mm_yr.tif` (stretched to `-30` to `+30 mm/yr`) as the surface texture.
   * Export as an interactive WebGL HTML scene or `.glTF`/`.glb` 3D mesh for engineering review.

---

## 8. Scaling to a Site-Agnostic Web Application

To transition this verified manual prototype into a multi-user web application supporting any global polygon:
* **Automated Auxiliary Data:** Replace manual masks/DEMs with `dem_stitcher` (auto-fetching Copernicus GLO-30) and **ESA WorldCover** (10 m global water/land-cover classification).
* **Algorithmic Reference Selection:** Automatically select the `MintPy` reference pixel by scoring non-water, low-slope (`< 10°`) pixels with mean temporal coherence `> 0.85` outside the user's target structure polygon.
* **Cloud-Native Task Queue:** Package the Python environment into a Docker container deployed in **AWS `us-west-2`** (colocated with NASA ASF's S3 bucket for `< 1 s` granule streaming), orchestrated asynchronously via **FastAPI + Celery + Redis**, and serve output Cloud-Optimized GeoTIFFs (COGs) through **TiTiler**.

---

## 9. Troubleshooting & Field Lessons Learned

1. **`conda-forge` `snaphu` Package Structure:** On `conda-forge`, `mamba install snaphu` installs NASA JPL's `snaphu-py` Python wrapper (`import snaphu; snaphu.unwrap(...)`) rather than a standalone `snaphu` CLI binary. Always call `snaphu.unwrap()` directly in Python.
2. **`MintPy` `FileNotFoundError` on Valid `ifgramStack.h5`:** `MintPy 1.6.4`'s `is_file_exist()` validator requires legacy ROI_PAC/ISCE root attributes (`WIDTH`, `LENGTH`, and `FILE_LENGTH`) inside both `ifgramStack.h5` and `geometryGeo.h5`. Always write these attributes when constructing custom HDF5 stacks.
3. **Multi-Frame Acquisitions on the Same Date:** Certain tracks (e.g., Track 104 and Track 140 over Guyana) split an AOI across two along-track frames on the same date. Deduplicate chips by acquisition date (retaining the frame with the highest count of finite non-zero pixels) before building SBAS pairs.
4. **Subprocess Working Directory Paths:** Always pass `os.path.abspath(cfg_path)` when invoking `smallbaselineApp.py` with `cwd=work_dir` to avoid relative path duplication.

---
5. **Blank `_amp_dB.tif` in QGIS:** Mask zero/NaN swath borders to `np.nan` (`nodata=np.nan`) and use a **2%-98% Cumulative Count Cut** stretch.
6. **Uniform Green Velocity Map:** Clamp QGIS velocity ramp (`RdYlBu`) to **`-30` to `+30 mm/yr`** so water-edge outliers do not wash out land contrast.

7. **Automatic Reference Point Selection (`RuntimeError: No pixel with average spatial coherence > 0.85`):** `MintPy` defaults to `mintpy.reference.minCoherence = 0.85`, which can fail on vegetated or opposite-look orbital tracks (such as Descending Track 140 over Guyana) where peak mean spatial coherence sits between `0.65` and `0.84`. Explicitly set `mintpy.reference.minCoherence = 0.65` in `smallbaselineApp.cfg` so both tracks select a stable structural reference pixel reliably.

8. **Shared Reference Datum on UTM Grids (`mintpy.reference.yx` & `maskFile = no`):** When `MintPy` stacks are geocoded in UTM meters (`X_UNIT = meters`), `mintpy.reference.lalo` interprets coordinates as degrees and raises `OUT of data coverage!`. Always compute the joint coherence pixel (`sqrt(coh_asc * coh_desc)`) in grid coordinates and set `mintpy.reference.yx = row, col` alongside `mintpy.reference.maskFile = no` so tidal water barriers in `maskConnComp.h5` do not reject valid structural benchmarks.
9. **Multi-Core `MintPy` & Parallel Unwrapping:** `MintPy` locks `OMP_NUM_THREADS = 1` per worker to avoid thread contention. Set `mintpy.compute.cluster = local` and `mintpy.compute.numWorker = 4` (or `all`) in `smallbaselineApp.cfg`, and unwrap independent pairs concurrently via `ProcessPoolExecutor`.

6. **Mixed Bandwidths & Re-Processed Granules (`_2005_` vs. `_4005_`):** Certain tracks acquire overlapping `20 MHz` (`_2005_`, `10 m x 5 m` spacing) and `40 MHz` (`_4005_`, `5 m x 5 m` spacing) frames or re-processed versions (`J_002` vs. `J_001`) on the same date. Filter granules to `_2005_` and deduplicate chips by date (preferring `_DHDH_M_` and highest valid pixel count) before pairing so array dimensions match identically and zero-day (`tbase = 0`) pairs are prevented.
7. **Adaptive Multilooking by AOI Size (`2 x 1` vs. `6 x 3` Looks):** For large regional plains (`> 4M` raw pixels, e.g., New Amsterdam), use `6 x 3` looks (`30 m x 30 m` square pixels). For focused dam polygons (`< 500k` raw pixels, e.g., Quirke TMA), use `2 x 1` looks (`10 m x 10 m` square pixels) to resolve narrow dam crests and internal divider dykes cleanly.

8. **Global 40 MHz (`_4005_`) Regional Observation Plans (e.g., India):** While North/South America background passes primarily use `20 MHz` (`_2005_`, `10 m x 5 m`), regions such as India primarily acquire `40 MHz` (`_4005_`, `5 m x 5 m` native spacing). Automatically select the dominant bandwidth per track and adjust multilooking (`2 x 2` on `5 m x 5 m` vs. `2 x 1` on `10 m x 5 m`) to maintain square `10 m x 10 m` ground pixels.
9. **Cross-UTM-Zone 2D Decomposition:** Sites near a 6-degree UTM meridian (such as Mullaperiyar Dam at `77.14°E`) can have Ascending and Descending tracks geocoded in adjacent UTM zones (`EPSG:32643` vs. `EPSG:32644`). Always read each track's `EPSG` independently during `rasterio.warp.reproject()`.
10. **Copernicus GLO-30 DEM & `topographicResidual = yes`:** For steep canyon dams, populate `geometryGeo.h5` with real `dem_stitcher` GLO-30 heights and `slantRangeDistance` (`935342.0 m`), write real `perpendicularBaseline` (`bperp`) differences into `ifgramStack.h5`, and enable `mintpy.topographicResidual = yes`.

---

## 10. Third-Party Software Attribution & License Compliance

| Software / Library | Authors / Maintainers | Official Repository | License | Commercial SaaS Notes |
| :--- | :--- | :--- | :--- | :--- |
| **`asf_search`** | Alaska Satellite Facility (ASF) | `https://github.com/asfadmin/Discovery-asf_search` | BSD-3-Clause | Permissive; retain copyright notice. |
| **`earthaccess`** | NSIDC / NASA Openscapes | `https://github.com/nsidc/earthaccess` | MIT | Permissive; retain copyright notice. |
| **`ISCE3`** | NASA JPL / Caltech | `https://github.com/isce-framework/isce3` | Apache-2.0 | Permissive; include NOTICE file. |
| **`snaphu-py` / `SNAPHU`** | NASA JPL (`snaphu-py`) & C. Chen / H. Zebker (Stanford) | `https://github.com/isce-framework/snaphu-py` | BSD-3-Clause (wrapper) / Stanford terms (C core) | Review Stanford SNAPHU license terms before commercial SaaS deployment. |
| **`MintPy`** | Zhang Yunjun et al. (Univ. of Miami / Caltech) | `https://github.com/insarlab/MintPy` | GPL-3.0 | Copyleft; if distributed or modified, source disclosure obligations apply. |
| **`PyAPS`** | Romain Jolivet et al. (Caltech) | `https://github.com/bakerunavco/PyAPS` | GPL-3.0 | Copyleft; same GPL-3.0 terms as MintPy. |
| **`dem_stitcher`** | Charlie Marshak et al. (NASA JPL) | `https://github.com/ACCESS-Cloud-Based-InSAR/dem_stitcher` | Apache-2.0 | Permissive; include NOTICE file. |
| **`SciPy` / `NumPy` / `Rasterio` / `h5py` / `Shapely` / `pyproj`** | Scientific Python & OSGeo Communities | `https://scipy.org` / `https://github.com/rasterio/rasterio` | BSD-3-Clause / MIT | Permissive; retain copyright notices. |
| **`tqdm`** | Casper da Costa-Luis et al. | `https://github.com/tqdm/tqdm` | MPL-2.0 / MIT | Permissive under MIT option. |
| **Python-Markdown** | Waylan Limberg et al. | `://github.com` | BSD-3-Clause | Permissive; retain copyright notice. |
| **WeasyPrint** | Kozea | `://github.com` | BSD-3-Clause | Permissive; retain copyright notice. |

| **PyVista / Trimesh** | Bane Sullivan, Alex Kaszynski & Michael Dawson-Haggerty | `://github.com` | MIT | Permissive; retain copyright notice. |

---

## 11. Generating the PDF Manual (`md_to_pdf.py`)

Compile this Markdown manual into a paginated PDF using **Python-Markdown** and **WeasyPrint**:

```bash
conda activate nisar-dam
python md_to_pdf.py NISAR_Dam_Stability_Pipeline_Manual.md NISAR_Dam_Stability_Pipeline_Manual_FINAL.pdf
```
