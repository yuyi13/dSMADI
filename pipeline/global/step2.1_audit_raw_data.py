#!/usr/bin/env python3
"""
Script: 03_audit_raw.py
Objective: Consolidate and validate GEE and FLUXNET raw-data inventories.
Author: Yi Yu, OpenAI Codex
Created: 2026-06-20
Last updated: 2026-08-25
Inputs: Raw product inventory CSV files under the configured scratch root.
Outputs: Consolidated raw inventory and summary CSV files.
Usage: python /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/03_audit_raw.py --stage pilot
Dependencies: Python standard library, pyyaml
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import date, timedelta
from pathlib import Path
import sys

from global_common import atomic_write_csv, load_config


ROOT = Path(__file__).resolve().parent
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
    """Require exactly one valid archive row for each site."""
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
    parser.add_argument("--stage", choices=("pilot", "full"), required=True)
    parser.add_argument(
        "--products",
        nargs="+",
        default=[
            "modis_lst",
            "modis_ndvi",
            "viirs_ndvi",
            "smap",
            "era5_netrad",
            "landsat",
            "fluxnet",
        ],
    )
    parser.add_argument("--site-id")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    config = load_config(CONFIG_PATH)
    scratch_root = Path(config["paths"]["scratch_root"])
    rows = read_inventories(
        [
            scratch_root / "raw",
            scratch_root / "inventory" / "raw",
        ]
    )
    rows = [
        row
        for row in rows
        if row.get("product") in args.products
        and (args.site_id is None or row.get("site_id") == args.site_id)
    ]
    rows, overlap_errors = deduplicate_inventory_rows(rows)
    errors = [*overlap_errors, *audit_rows(rows)]
    required_sites = (
        [args.site_id]
        if args.site_id
        else list(config["fluxnet"]["site_ids"])
    )
    if "fluxnet" in args.products:
        errors.extend(audit_fluxnet_sites(rows, required_sites))
    if args.stage == "full":
        errors.extend(
            audit_full_coverage(
                rows,
                args.products,
                required_sites,
                date.fromisoformat(
                    str(config["dates"]["download_start"])
                ),
                date.fromisoformat(
                    str(config["dates"]["download_end"])
                ),
            )
        )

    inventory_root = scratch_root / "inventory"
    fieldnames = sorted({key for row in rows for key in row})
    if fieldnames:
        atomic_write_csv(
            rows,
            inventory_root / "raw_inventory.csv",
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
        inventory_root / "raw_summary.csv",
        ["category", "count"],
    )
    for error in errors:
        print(error, file=sys.stderr)
    print(f"Audited {len(rows)} rows; {len(errors)} error(s).")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
