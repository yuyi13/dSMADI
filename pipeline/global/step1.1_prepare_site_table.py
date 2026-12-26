#!/usr/bin/env python3
"""
Script: step1.1_prepare_site_table.py
Objective: Add a site to the site table, complete its box and its Landsat path and row, and check all rows.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-06-20
Last updated: 2026-12-25
Inputs: config/sites.csv, workflow_config.yaml, the paths file, and an Earth Engine login when a Landsat path and row has to be found.
Outputs: config/sites.csv with the new or completed rows.
Usage: python pipeline/global/step1.1_prepare_site_table.py --site-id Narrabri --lat -30.27 --lon 149.80
Dependencies: earthengine-api, numpy, pyyaml, rasterio
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from datetime import timedelta
from pathlib import Path
import sys
from typing import Callable

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "functions"))

from global_common import (  # noqa: E402
    DOWNLOAD_END,
    DOWNLOAD_START,
    SITE_COLUMNS,
    Site,
    atomic_write_csv,
    earth_engine_project,
    load_config,
    load_sites,
    read_site_rows,
    site_from_row,
)


CONFIG_PATH = ROOT / "workflow_config.yaml"
BOX_COLUMNS = ("min_lon", "min_lat", "max_lon", "max_lat")


def default_box(lat: float, lon: float) -> dict[str, str]:
    """Place a box of 1 degree around a site, centred on its coordinates rounded to 0.1 degree."""
    centre_lat, centre_lon = round(lat, 1), round(lon, 1)
    edges = (centre_lon - 0.5, centre_lat - 0.5, centre_lon + 0.5, centre_lat + 0.5)
    return {name: f"{edge:.1f}" for name, edge in zip(BOX_COLUMNS, edges, strict=True)}


def summarise_scenes(
    paths: list[int],
    rows: list[int],
    covered: list[float],
    inside: list[int],
) -> list[dict]:
    """Average the box coverage of single scenes by Landsat path and row."""
    groups = defaultdict(list)
    for path, row, share, contains in zip(paths, rows, covered, inside, strict=True):
        groups[int(path), int(row)].append((float(share), float(contains)))
    return [
        {
            "path": path,
            "row": row,
            "scenes": len(values),
            "covered": sum(share for share, _ in values) / len(values),
            "inside": sum(contains for _, contains in values) / len(values),
        }
        for (path, row), values in groups.items()
    ]


def choose_landsat(candidates: list[dict]) -> dict:
    """Choose the path and row that covers most of the box and contains the site.

    A path and row with less than half the scenes of the most frequent one is left out,
    because Landsat observes some places only now and then.
    """
    if not candidates:
        raise ValueError("Landsat 8/9 has no surface temperature scene over the box.")
    most_scenes = max(item["scenes"] for item in candidates)
    usable = [
        item
        for item in candidates
        if 2 * item["scenes"] >= most_scenes and item["inside"] >= 0.9
    ]
    if not usable:
        raise ValueError(
            "No Landsat path and row contains the site in a regular series; "
            "give one with --landsat-path and --landsat-row."
        )
    return max(
        usable,
        key=lambda item: (item["covered"], item["scenes"], -item["path"], -item["row"]),
    )


def find_landsat(site: Site) -> dict:
    """Ask Earth Engine for the scenes of the download period and choose a path and row."""
    import ee

    box = ee.Geometry.Rectangle(list(site.bounds), proj="EPSG:4326", geodesic=False)
    place = ee.Geometry.Point([site.lon, site.lat])
    box_area = box.area(100)
    scenes = (
        ee.ImageCollection("LANDSAT/LC08/C02/T1_L2")
        .merge(ee.ImageCollection("LANDSAT/LC09/C02/T1_L2"))
        .filterDate(
            DOWNLOAD_START.isoformat(),
            (DOWNLOAD_END + timedelta(days=1)).isoformat(),
        )
        .filterBounds(box)
        .filter(ee.Filter.eq("PROCESSING_LEVEL", "L2SP"))
    )

    def describe(image):
        footprint = image.geometry(100)
        return ee.Feature(
            None,
            {
                "path": image.get("WRS_PATH"),
                "row": image.get("WRS_ROW"),
                "covered": footprint.intersection(box, 100).area(100).divide(box_area),
                "inside": ee.Algorithms.If(footprint.contains(place, 100), 1, 0),
            },
        )

    table = ee.FeatureCollection(scenes.map(describe))
    columns = ("path", "row", "covered", "inside")
    values = ee.Dictionary(
        {name: table.aggregate_array(name) for name in columns}
    ).getInfo()
    return choose_landsat(summarise_scenes(*(values[name] for name in columns)))


def apply_options(rows: list[dict[str, str]], args: argparse.Namespace) -> bool:
    """Add the site of the options, or fill empty or given cells of a site in the table."""
    given = {
        "site_name": args.site_name,
        "utc_offset_hours": args.utc_offset_hours,
        "landsat_path": args.landsat_path,
        "landsat_row": args.landsat_row,
    }
    if args.site_id is None:
        if args.lat is not None or args.lon is not None or any(
            value is not None for value in given.values()
        ):
            raise ValueError("Name the site of these options with --site-id.")
        return False
    if (args.landsat_path is None) != (args.landsat_row is None):
        raise ValueError("Give --landsat-path and --landsat-row together.")
    matches = [row for row in rows if row["site_id"] == args.site_id]
    if matches and (args.lat is not None or args.lon is not None):
        raise ValueError(
            f"{args.site_id} is already in the site table; edit its row to move the site."
        )
    if not matches and (args.lat is None or args.lon is None):
        raise ValueError(f"{args.site_id} is a new site and needs --lat and --lon.")
    if matches:
        row = matches[0]
    else:
        row = dict.fromkeys(rows[0] if rows else SITE_COLUMNS, "")
        row.update(
            site_id=args.site_id,
            site_name=args.site_id,
            lat=f"{args.lat:.10g}",
            lon=f"{args.lon:.10g}",
        )
        rows.append(row)
    for name, value in given.items():
        if value is not None:
            row[name] = f"{value:g}" if isinstance(value, float) else str(value)
    return True


def complete_rows(
    rows: list[dict[str, str]],
    find: Callable[[Site], dict] | None,
) -> list[str]:
    """Fill the empty boxes and, with a search function, the empty Landsat cells."""
    notes = []
    for row in rows:
        if all(not row[name] for name in BOX_COLUMNS):
            row.update(default_box(float(row["lat"]), float(row["lon"])))
            notes.append(f"{row['site_id']}: box of 1 degree around the site")
        site = site_from_row(row)
        if site.landsat_path is None and find is not None:
            choice = find(site)
            row["landsat_path"], row["landsat_row"] = str(choice["path"]), str(choice["row"])
            notes.append(
                f"{site.site_id}: Landsat path and row {choice['path']:03d}/{choice['row']:03d}, "
                f"{choice['scenes']} scenes that cover {choice['covered']:.0%} of the box"
            )
    return notes


def parse_args(arguments: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site-id", help="site to add, or to complete with the options below")
    parser.add_argument("--site-name")
    parser.add_argument("--lat", type=float, help="latitude in degrees, south is negative")
    parser.add_argument("--lon", type=float, help="longitude in degrees, west is negative")
    parser.add_argument(
        "--utc-offset-hours",
        type=float,
        help="standard time of the flux tower minus UTC; needed for the evaluation at a tower",
    )
    parser.add_argument("--landsat-path", type=int)
    parser.add_argument("--landsat-row", type=int)
    parser.add_argument(
        "--without-landsat",
        action="store_true",
        help="leave the Landsat path and row empty, which is enough for the 5 km index",
    )
    parser.add_argument("--gee-project")
    return parser.parse_args(arguments)


def main() -> int:
    args = parse_args()
    config = load_config(CONFIG_PATH)
    table_path = Path(config["paths"]["site_table"])
    rows = read_site_rows(table_path)
    before = [dict(row) for row in rows]
    apply_options(rows, args)

    def find(site: Site) -> dict:
        import ee

        ee.Initialize(project=earth_engine_project(config, args.gee_project))
        return find_landsat(site)

    for note in complete_rows(rows, None if args.without_landsat else find):
        print(note, flush=True)
    if rows != before:
        atomic_write_csv(rows, table_path, list(rows[0]))
        print(f"wrote {table_path}", flush=True)
    for site in load_sites(table_path):
        landsat = (
            "no Landsat path and row"
            if site.landsat_path is None
            else f"Landsat {site.landsat_path:03d}/{site.landsat_row:03d}"
        )
        print(
            f"checked {site.site_id}: {site.lat:.4f}, {site.lon:.4f}; "
            f"box {site.bounds}; {landsat}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)
