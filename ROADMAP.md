# Project Roadmap & Session Log — NISAR Dam & Embankment Stability Pipeline

## Completed & Field-Verified (v2.3)
- [x] **6-Phase Core Pipeline (`01`–`06`):** ASF discovery, HTTP byte-range HDF5 subsetting (`_2005_` bandwidth filter), `snaphu.unwrap()` parallel unwrapping, `MintPy` SBAS inversion with shared UTM reference datum (`mintpy.reference.yx` + `maskFile = no`), 2D Vertical & East–West decomposition, and Copernicus GLO-30 3D `.glb` mesh export (100-unit Blender/WebGL scale).
- [x] **Site 1 Verified:** New Amsterdam, Guyana (`EPSG:32621`, Coastal sea defenses & Berbice River embankments at `30 m x 30 m` resolution).
- [x] **Site 2 Verified:** Quirke TMA, Elliot Lake, Ontario (`EPSG:32617`, Canadian Shield tailings containment dams at `10 m x 10 m` resolution).
- [x] **Documentation & Version Control:** `NISAR_Dam_Stability_Pipeline_Manual.md`, `README.md`, `NISAR_Dam_Stability_Pipeline_Manual_FINAL.pdf` (v2.3), and `environment.yml` synced on GitHub (`manojkgme/nisar-dam-insar`).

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

## Future Validation Milestone: Phase 7 — Steep-Terrain BC Hydro Dam
- [ ] Validate on a local British Columbia mountain reservoir dam (e.g., **Coquitlam Dam**, **Ruskin Dam**, **Stave Falls Dam**, or **Strathcona Dam** on Vancouver Island) with `dem_stitcher` GLO-30 DEM (`mintpy.topographicResidual = yes`) and `PyAPS` ERA5 tropospheric delay removal.
