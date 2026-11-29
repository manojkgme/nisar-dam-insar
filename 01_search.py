# Attribution:
# - asf_search (BSD-3-Clause, Alaska Satellite Facility): https://github.com
# - shapely (BSD-3-Clause): https://github.com

import os
import json
import asf_search as asf
from shapely.geometry import box


def main():
    os.makedirs("outputs", exist_ok=True)

    with open("config_site.json", "r") as f:
        cfg = json.load(f)

    min_lon, min_lat, max_lon, max_lat = cfg["bbox_wgs84"]
    aoi_wkt = box(min_lon, min_lat, max_lon, max_lat).wkt

    results = asf.search(
        platform=[asf.PLATFORM.NISAR],
        processingLevel=[asf.PRODUCT_TYPE.GSLC],
        intersectsWith=aoi_wkt,
        start=cfg["start_date"],
        end=cfg["end_date"],
    )

    print(f"Total NISAR GSLC granules found for '{cfg['site_name']}': {len(results)}\n")

    for r in results:
        props = r.properties
        print(
            f"Date: {props.get('startTime')[:10]} | "
            f"Direction: {props.get('flightDirection')} | "
            f"Track: {props.get('pathNumber')} | "
            f"Mode: {props.get('beamModeType')} | "
            f"Granule: {props.get('sceneName')}"
        )

    out_path = os.path.join("outputs", "search_results.json")
    with open(out_path, "w") as out:
        json.dump([r.geojson() for r in results], out, indent=2)

    print(f"\nSaved search metadata to {out_path}")


if __name__ == "__main__":
    main()
