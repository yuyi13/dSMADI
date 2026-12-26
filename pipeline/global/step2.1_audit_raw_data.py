#!/usr/bin/env python3
"""
Script: step2.1_audit_raw_data.py
Objective: Join the inventories of all downloads and check them for failures, duplicates, missing files, and missing dates.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-06-20
Last updated: 2026-12-25
Inputs: Inventories and files of steps 1.2 and 1.3 below <scratch_root>, and of the FLUXNET archives (pipeline/fluxnet).
Outputs: <scratch_root>/inventory/raw_inventory.csv and raw_summary.csv, with the site ID at the end for one site; exit status 1 when a check fails.
Usage: python pipeline/global/step2.1_audit_raw_data.py [--site-id US-Mo3] [--products modis_lst modis_ndvi smap ...] [--partial]
Dependencies: numpy, pyyaml, rasterio
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import date, timedelta
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "functions"))

from global_common import atomic_write_csv, load_config, select_sites  # noqa: E402


CONFIG_PATH = ROOT / "workflow_config.yaml"
VALID_VERSION = "global_v1"
PATH_FIELDS = (
    "intermediate_path",
    "moderate_path",
    "fusion_path",
    "native_path",
    "archive_path",
)


def row_key(row: dict) -> str:
    """Build the uniqueness and diagnostic key for one inventory row."""
    parts = [
        row.get("product", ""),
        row.get("site_id", ""),
        row.get("date", ""),
    ]
    if row.get("product") == "landsat":
        parts.append(row.get("scene_id", ""))
    return "/".join(parts)


def valid_processing_version(value: str) -> bool:
    """Recognize workflow-owned raw-product processing versions."""
    return (
        value == VALID_VERSION
        or value.startswith("native_to_wgs84_")
        or value.startswith("landsat_c2_l2_")
        or value.startswith("era5_land_hourly_netrad_")
    )


def deduplicate_inventory_rows(
    rows: list[dict],
) -> tuple[list[dict], list[str]]:
    """Collapse benign restart overlaps while reporting path conflicts."""
    grouped: dict[str, list[dict]] = {}
    for row in rows:
        grouped.setdefault(row_key(row), []).append(row)
    priorities = {
        "downloaded": 5,
        "ok": 5,
        "skipped_valid": 4,
        "missing_source": 2,
        "failed": 1,
    }
    deduplicated = []
    errors = []
    for key, candidates in grouped.items():
        for field in (*PATH_FIELDS, "processing_version"):
            values = {
                row.get(field, "")
                for row in candidates
                if row.get(field, "")
                and row.get("status") not in {"failed", "missing_source"}
            }
            if len(values) > 1:
                errors.append(f"conflicting_overlap:{key}:{field}")
        selected = max(
            enumerate(candidates),
            key=lambda item: (
                priorities.get(item[1].get("status", ""), 0),
                item[0],
            ),
        )[1]
        deduplicated.append(selected)
    return deduplicated, errors


def audit_rows(rows: list[dict]) -> list[str]:
    """Apply generic status, version, uniqueness, and file checks."""
    errors = []
    counts = Counter(row_key(row) for row in rows)
    errors.extend(
        f"duplicate:{key}"
        for key, count in counts.items()
        if count > 1
    )
    for row in rows:
        key = row_key(row)
        status = row.get("status", "")
        if status == "failed":
            errors.append(f"failed:{key}")
            continue
        if status == "missing_source":
            continue
        if not valid_processing_version(
            row.get("processing_version", "")
        ):
            errors.append(f"invalid_version:{key}")
            continue
        paths = [
            Path(row[field])
            for field in PATH_FIELDS
            if row.get(field)
        ]
        if not paths or any(not path.exists() for path in paths):
            errors.append(f"missing_file:{key}")
    return errors


def audit_fluxnet_sites(
    rows: list[dict],
    required_sites: list[str],
) -> list[str]:
    """Require exactly one valid archive with the variables of the tower index for each site."""
    valid_sites = Counter(
        row["site_id"]
        for row in rows
        if row.get("product") == "fluxnet"
        and row.get("status") == "ok"
        and row.get("archive_path")
        and Path(row["archive_path"]).exists()
    )
    errors = []
    for site_id in required_sites:
        if valid_sites[site_id] == 0:
            errors.append(f"missing_fluxnet:{site_id}")
        elif valid_sites[site_id] > 1:
            errors.append(f"duplicate_fluxnet:{site_id}")
    errors.extend(
        f"fluxnet_lacks:{row['site_id']}:{row['missing_for_index']}"
        for row in rows
        if row.get("product") == "fluxnet"
        and row["site_id"] in required_sites
        and row.get("missing_for_index")
    )
    return errors


def read_inventories(roots: list[Path]) -> list[dict]:
    """Read source inventories from raw-data and inventory directories."""
    rows = []
    for root in roots:
        for path in sorted(root.rglob("*.csv")):
            if path.name in {
                "raw_inventory.csv",
                "raw_summary.csv",
                "selected_products.csv",
            } or path.name.startswith("fluxnet_shuttle_snapshot_"):
                continue
            with path.open(newline="", encoding="utf-8-sig") as handle:
                reader = csv.DictReader(handle)
                if reader.fieldnames is None or not {
                    "site_id",
                    "product",
                    "status",
                }.issubset(reader.fieldnames):
                    continue
                rows.extend(reader)
    return rows


def expected_dates(start: date, end: date) -> set[str]:
    """Return ISO dates over an inclusive interval."""
    return {
        (start + timedelta(days=offset)).isoformat()
        for offset in range((end - start).days + 1)
    }


def audit_full_coverage(
    rows: list[dict],
    products: list[str],
    site_ids: list[str],
    start: date,
    end: date,
) -> list[str]:
    """Require one daily inventory row for each moderate product and site."""
    expected = expected_dates(start, end)
    errors = []
    for product in products:
        if product in {"landsat", "fluxnet"}:
            continue
        for site_id in site_ids:
            present = {
                row.get("date")
                for row in rows
                if row.get("product") == product
                and row.get("site_id") == site_id
            }
            missing = expected - present
            if missing:
                errors.append(
                    f"incomplete:{product}/{site_id}:{len(missing)}"
                )
    return errors


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site-id", help="one site; without it all sites of the table")
    parser.add_argument(
        "--products",
        nargs="+",
        choices=(
            "modis_lst",
            "modis_ndvi",
            "viirs_ndvi",
            "smap",
            "landsat",
            "era5_netrad",
            "fluxnet",
        ),
        default=["modis_lst", "modis_ndvi", "smap"],
        help="downloads to check; the default is the input of the 5 km index",
    )
    parser.add_argument(
        "--partial",
        action="store_true",
        help="check the downloads that exist without asking for every day of the period",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    config = load_config(CONFIG_PATH)
    scratch_root = Path(config["paths"]["scratch_root"])
    roots = [scratch_root / "raw", scratch_root / "inventory" / "raw"]
    if "fluxnet" in args.products:
        roots.append(Path(config["paths"]["fluxnet_root"]))
    rows = read_inventories(roots)
    rows = [
        row
        for row in rows
        if row.get("product") in args.products
        and (args.site_id is None or row.get("site_id") == args.site_id)
    ]
    rows, overlap_errors = deduplicate_inventory_rows(rows)
    errors = [*overlap_errors, *audit_rows(rows)]

    # Net radiation and FLUXNET archives belong to the sites with a tower.
    tower_products = {"era5_netrad", "fluxnet"}
    required = {}
    for needs in (None, "utc_offset_hours"):
        products = [name for name in args.products if (name in tower_products) == bool(needs)]
        if products:
            sites = select_sites(config, args.site_id, needs)
            required |= dict.fromkeys(products, [site.site_id for site in sites])
    if "fluxnet" in required:
        errors.extend(audit_fluxnet_sites(rows, required["fluxnet"]))
    if not args.partial:
        start = date.fromisoformat(str(config["dates"]["download_start"]))
        end = date.fromisoformat(str(config["dates"]["download_end"]))
        for product, site_ids in required.items():
            errors.extend(audit_full_coverage(rows, [product], site_ids, start, end))

    inventory_root = scratch_root / "inventory"
    suffix = "" if args.site_id is None else f"_{args.site_id}"
    fieldnames = sorted({key for row in rows for key in row})
    if fieldnames:
        atomic_write_csv(
            rows,
            inventory_root / f"raw_inventory{suffix}.csv",
            fieldnames,
        )
    summary = [
        {"category": category, "count": count}
        for category, count in sorted(
            Counter(error.split(":", 1)[0] for error in errors).items()
        )
    ]
    summary.append({"category": "inventory_rows", "count": len(rows)})
    atomic_write_csv(
        summary,
        inventory_root / f"raw_summary{suffix}.csv",
        ["category", "count"],
    )
    for error in errors:
        print(error, file=sys.stderr)
    print(f"Audited {len(rows)} rows; {len(errors)} error(s).")
    return 1 if errors else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)
