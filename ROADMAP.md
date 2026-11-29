# Project Roadmap & Session Log — NISAR Dam & Embankment Stability Pipeline

## Completed & Field-Verified (v2.4.0)
- [x] **6-Phase Core Pipeline (`01`–`06`):** ASF discovery, HTTP byte-range HDF5 subsetting (auto-selecting `40 MHz` `_4005_` vs. `20 MHz` `_2005_` bandwidths), `snaphu.unwrap()` parallel unwrapping, `MintPy` SBAS inversion with shared UTM reference datum (`mintpy.reference.yx` + `maskFile = no`), Copernicus GLO-30 DEM topographic residual removal (`dem_stitcher` + `slantRangeDistance` + real `bperp` + `mintpy.topographicResidual = yes`), cross-UTM-zone 2D Vertical & East–West decomposition, and 3D `.glb` mesh export (100-unit Blender/WebGL scale).
- [x] **Site 1 Verified:** New Amsterdam, Guyana (`EPSG:32621`, `20 MHz` `_2005_`, Coastal sea defenses & Berbice River embankments at `30 m x 30 m` resolution).
- [x] **Site 2 Verified:** Quirke TMA, Elliot Lake, Ontario (`EPSG:32617`, `20 MHz` `_2005_`, Canadian Shield tailings containment dams at `10 m x 10 m` resolution).
- [x] **Site 3 Verified (Phase 7 Steep-Terrain Validation):** Mullaperiyar Dam, Western Ghats, Kerala, India (`EPSG:32643` / `EPSG:32644` cross-UTM, `40 MHz` `_4005_` ultra-high-resolution mode with GLO-30 DEM residual removal at `10 m x 10 m` resolution).
- [x] **Documentation & Release (`v2.4.0`):** `NISAR_Dam_Stability_Pipeline_Manual.md`, `README.md`, `NISAR_Dam_Stability_Pipeline_Manual_FINAL.pdf` (v2.4), `environment.yml`, GNU GPL-3.0 `LICENSE` / `NOTICE`, and GitHub Release `v2.4.0` (`manojkgme/nisar-dam-insar`).

## Next Session Tester: Phase 7B — Antarctica Ice Shelf & Grounding-Line Validation (`EPSG:3031`)
- [ ] **Antarctic Polar Stereographic (`EPSG:3031`) Support:** Test NISAR left-looking L-band coverage south of `60°S` (e.g., Pine Island Glacier, Thwaites Glacier, or Ross Ice Shelf grounding line), checking earliest available granules (`start_date` from late 2025 / 2026), dry firn coherence, `EPSG:3031` grid alignment in `02`–`05`, and polar DEM fallback (`REMA` / `BEDMAP` where Copernicus `GLO-30` ends) in `06_export_3d_mesh.py`.

## Next Session Resume Point: Phase 8 — Production-Identical Local Docker Web App
- **Branch Strategy:** Create branch `feat/phase8-docker-app` off `main`.
- **Architecture (`docker-compose.yml`):**
  1. `redis` (`redis:7-alpine`) — Celery message broker & job status backend.
  2. `web` (`mambaorg/micromamba` + `FastAPI` + `TiTiler` + static `index.html`) — Serves Leaflet polygon drawing UI, REST job endpoints, live COG map tiles (`/cog/tiles/...` clamped `-30` to `+30 mm/yr` `RdYlBu`), and split-screen Three.js `.glb` 3D viewer on `http://localhost:8000`.
  3. `worker` (`xvfb-run -a celery ...`) — Executes Phases `01` through `06` asynchronously per job ID inside `./jobs/<job_id>`, mounting host `~/.netrc` read-only for NASA Earthdata streaming.
- **Files to Create Next:**
  - `Dockerfile` & `docker-compose.yml` (plus adding `fastapi`, `uvicorn`, `celery`, `redis-py`, `titiler.application` to `environment.yml`)
  - `app/tasks.py` (Celery background runner)
  - `app/main.py` (FastAPI + TiTiler router)
  - `app/static/index.html` (Leaflet map + Three.js `.glb` viewer)

## Future Enhancement Backlog
- [ ] **ERA5 Atmospheric Delay (`PyAPS`):** Integrate optional `mintpy.troposphericDelay.method = pyaps` when CDS API credentials (`~/.cdsapirc`) are mounted into the Docker worker.
- [ ] **Automated Water/Land-Cover Masking:** Integrate **ESA WorldCover 10 m** classification for automated reference point scoring (`slope < 10°`, non-water, coherence `> 0.85`).
