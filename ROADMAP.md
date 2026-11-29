# Project Roadmap & Session Log — NISAR Dam & Embankment Stability Pipeline

## Completed & Field-Verified (v2.3)
- [x] **6-Phase Core Pipeline (`01`–`06`):** ASF discovery, HTTP byte-range HDF5 subsetting, `snaphu.unwrap()` parallel unwrapping, `MintPy` SBAS inversion with shared UTM reference datum (`mintpy.reference.yx`), 2D Vertical & East–West decomposition, and Copernicus GLO-30 3D `.glb` mesh export.
- [x] **Site 1 Verified:** New Amsterdam, Guyana (`EPSG:32621`, Coastal sea defenses & Berbice River embankments).
- [x] **Site 2 Verified:** Quirke TMA, Elliot Lake, Ontario (`EPSG:32617`, Canadian Shield tailings containment dams at `10 m x 10 m` resolution).
- [x] **Documentation:** `NISAR_Dam_Stability_Pipeline_Manual.md`, `README.md`, and `NISAR_Dam_Stability_Pipeline_Manual_FINAL.pdf` (v2.3).

## Upcoming Milestones
- [ ] **Phase 7 — Steep-Terrain BC Hydro Dam Validation:** Test on a British Columbia mountain reservoir dam (e.g., Coquitlam Dam, Ruskin Dam, Stave Falls Dam, or Strathcona Dam on Vancouver Island) with `dem_stitcher` GLO-30 DEM (`mintpy.topographicResidual = yes`) and `PyAPS` ERA5 tropospheric delay removal.
- [ ] **Phase 8 — Site-Agnostic Web Application:** Docker container (`AWS us-west-2`), FastAPI + Celery + Redis job queue, automated ESA WorldCover water masking, and interactive Three.js `.glb` + TiTiler COG web viewer.
