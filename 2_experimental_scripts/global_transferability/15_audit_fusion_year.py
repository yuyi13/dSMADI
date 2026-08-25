#!/usr/bin/env python3
"""
Script: 15_audit_fusion_year.py
Objective: Gate each yearly fusion array on complete inventories and required output files.
Author: Yi Yu, OpenAI Codex
Created: 2026-07-27
Last updated: 2026-08-25
Inputs: FUSION_YEAR or --year, full-buffer gap-fill inventories, yearly fusion inventories, and fusion outputs.
Outputs: A yearly JSON audit under /g/data/ym05/agri_drought/global_transferability.
Usage: python /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/15_audit_fusion_year.py --year 2019
Dependencies: Python standard library
"""

from __future__ import annotations

import argparse
import csv
from datetime import date
import json
import os
from pathlib import Path
import tempfile


SCRATCH_ROOT = Path("/scratch/os22/yy4778/agri_drought/global")
RESULT_ROOT = Path("/g/data/ym05/agri_drought/global_transferability")
SITES = ("CH-Oe2", "US-Mo3", "CN-Dmn")
PROCESSING_VERSION = "python_ubestarfm_target_wrs_v2"
ALLOWED_STATUSES = {
    "fused",
    "skipped_valid",
    "outside_reference_support",
}


def parse_args() -> argparse.Namespace:
    """Parse the audit year from the CLI or PBS environment."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--year",
        type=int,
        default=int(os.environ.get("FUSION_YEAR", "0")),
    )
    args = parser.parse_args()
    if args.year < 2015 or args.year > 2024:
        parser.error("--year must be from 2015 through 2024.")
    return args


def year_bounds(year: int) -> tuple[date, date]:
    """Return the workflow-supported interval for one submission year."""
    start = date(year, 1, 1)
    end = date(year, 12, 31)
    if year == 2015:
        start = date(2015, 8, 1)
    if year == 2024:
        end = date(2024, 3, 31)
    return start, end


def read_rows(path: Path) -> list[dict[str, str]]:
    """Read one required CSV inventory."""
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(path)
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def expected_dates(
    series: str,
    site_id: str,
    start: date,
    end: date,
) -> set[str]:
    """Read the exact moderate-series dates expected in a yearly run."""
    path = (
        SCRATCH_ROOT
        / "inventory"
        / "gapfill"
        / f"{series}_{site_id}_20150801_20240331.csv"
    )
    rows = read_rows(path)
    dates = {
        row["date"]
        for row in rows
        if start <= date.fromisoformat(row["date"]) <= end
    }
    if not dates:
        raise RuntimeError(f"No expected dates in {path} for {start}/{end}.")
    return dates


def audit_case(
    year: int,
    site_id: str,
    target: str,
    source_key: str,
    coarse_series: str,
) -> list[str]:
    """Audit one of the nine site/target/source cases for a year."""
    start, end = year_bounds(year)
    inventory = (
        SCRATCH_ROOT
        / "inventory"
        / "fusion"
        / (
            f"fusion_{target}_{source_key}_{site_id}_"
            f"{start:%Y%m%d}_{end:%Y%m%d}.csv"
        )
    )
    errors = []
    try:
        rows = read_rows(inventory)
    except FileNotFoundError:
        return [f"missing_inventory:{inventory}"]

    keys = [row.get("date", "") for row in rows]
    expected = expected_dates(coarse_series, site_id, start, end)
    present = set(keys)
    if len(keys) != len(present):
        errors.append(f"duplicate_dates:{inventory}")
    missing = expected - present
    unexpected = present - expected
    if missing:
        errors.append(f"missing_dates:{inventory}:{len(missing)}")
    if unexpected:
        errors.append(f"unexpected_dates:{inventory}:{len(unexpected)}")

    expected_ndvi_source = "" if target == "lst" else source_key
    for row in rows:
        row_key = f"{target}/{source_key}/{site_id}/{row.get('date', '')}"
        if row.get("site_id") != site_id:
            errors.append(f"wrong_site:{row_key}")
        if row.get("target") != target:
            errors.append(f"wrong_target:{row_key}")
        if row.get("ndvi_source", "") != expected_ndvi_source:
            errors.append(f"wrong_ndvi_source:{row_key}")
        if row.get("processing_version") != PROCESSING_VERSION:
            errors.append(f"wrong_processing_version:{row_key}")
        status = row.get("status", "")
        if status not in ALLOWED_STATUSES:
            errors.append(f"invalid_status:{row_key}:{status}")
            continue
        if status == "outside_reference_support":
            continue
        for field in ("output_path", "model_path", "manifest_path"):
            value = row.get(field, "")
            path = Path(value) if value else None
            if path is None or not path.is_file() or path.stat().st_size == 0:
                errors.append(f"missing_{field}:{row_key}:{value}")
    return errors


def atomic_write_json(payload: dict, path: Path) -> None:
    """Write the yearly audit without exposing a partial result."""
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{path.name}.",
        suffix=".tmp",
        dir=path.parent,
    )
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=2, sort_keys=True)
            handle.write("\n")
        os.replace(temporary_name, path)
    finally:
        temporary = Path(temporary_name)
        if temporary.exists():
            temporary.unlink()


def main() -> int:
    """Audit all nine cases and return a dependency-safe exit status."""
    args = parse_args()
    errors = []
    cases = (
        ("lst", "none", "modis_lst"),
        ("ndvi", "modis", "modis_ndvi"),
        ("ndvi", "viirs", "viirs_ndvi"),
    )
    for target, source_key, coarse_series in cases:
        for site_id in SITES:
            errors.extend(
                audit_case(
                    args.year,
                    site_id,
                    target,
                    source_key,
                    coarse_series,
                )
            )
    output = RESULT_ROOT / f"fusion_year_audit_{args.year}.json"
    atomic_write_json(
        {
            "year": args.year,
            "status": "passed" if not errors else "failed",
            "case_count": 9,
            "errors": errors,
        },
        output,
    )
    if errors:
        for error in errors:
            print(error)
        print(f"Yearly fusion audit failed: {output}")
        return 2
    print(f"Yearly fusion audit passed: {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
