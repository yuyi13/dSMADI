#!/usr/bin/env python3
"""
Script: step3.2_audit_index_inputs.py
Objective: Check the gap-filled 5 km LST and NDVI series before the index calculation.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-07-28
Last updated: 2026-12-25
Inputs: Raw 0.05 degree rasters (step 1.2) and gap-filled rasters, masks, and inventories (step 3.1).
Outputs: <result_root>/smadi_input_audit.csv, or smadi_input_audit_<site>.csv for one site; exit status 1 when a check fails.
Usage: python pipeline/global/step3.2_audit_index_inputs.py [--site-id US-Mo3] [--ndvi-source modis|viirs|all]
Dependencies: numpy, pyyaml, rasterio
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import date, datetime
from pathlib import Path
import sys

import numpy as np
import rasterio

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "functions"))

from global_common import (  # noqa: E402
    GridSpec,
    Site,
    atomic_write_csv,
    load_config,
    select_sites,
)


CONFIG_PATH = ROOT / "workflow_config.yaml"
DEFAULT_PROCESSING_VERSION = "sg_gapfill_smadi_0p05_v1"
PROCESSING_VERSIONS = {
    "modis_lst": "sg_gapfill_mod21a1d_sg31_min5_0p05_v1",
    "modis_ndvi": (
        "sg_gapfill_mcd43a4_all_processed_sg31_min5_0p05_v3"
    ),
    "viirs_ndvi": "sg_gapfill_vnp43ia4_all_processed_0p05_v2",
}
SERIES_RANGES = {
    "modis_lst": (250.0, 350.0, "LST_1KM"),
    "modis_ndvi": (-1.0, 1.0, "MODIS_NDVI_NBAR"),
    "viirs_ndvi": (-1.0, 1.0, "VIIRS_NDVI_NBAR"),
}
ALLOWED_STATUSES = {
    "gap_filled",
    "edge_copied",
    "incomplete_window_copied",
    "skipped_valid",
}


def read_inventory(path: Path) -> list[dict[str, str]]:
    """Read one required CSV inventory."""
    if not path.is_file() or path.stat().st_size == 0:
        return []
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def raw_dates(
    scratch_root: Path,
    series: str,
    site_id: str,
    start: date,
    end: date,
) -> set[str]:
    """Return exact in-period dates represented by raw native-grid files."""
    root = scratch_root / "raw" / "gee" / series / site_id
    dates = set()
    for path in root.rglob(f"{series}_{site_id}_*_0p05.tif"):
        parts = path.stem.split("_")
        try:
            day = datetime.strptime(parts[-2], "%Y%m%d").date()
        except (ValueError, IndexError):
            continue
        if start <= day <= end:
            dates.add(day.isoformat())
    return dates


def validate_raster(
    path: Path,
    site: Site,
    value_range: tuple[float, float],
    band_name: str,
    processing_version: str,
) -> str | None:
    """Return one concise validation reason, or None for a valid raster."""
    if not path.is_file():
        return "missing_filled"
    grid = GridSpec.for_site(site, 0.05)
    try:
        with rasterio.open(path) as source:
            if (
                source.shape != grid.shape
                or source.crs is None
                or source.crs.to_epsg() != 4326
                or not source.transform.almost_equals(
                    grid.transform,
                    precision=12,
                )
            ):
                return "invalid_grid"
            if (
                source.count != 1
                or source.dtypes != ("float32",)
                or source.descriptions != (band_name,)
            ):
                return "invalid_band_contract"
            if (
                source.tags().get("processing_version")
                != processing_version
            ):
                return "invalid_raster_version"
            values = source.read(1, masked=True)
            finite = np.asarray(values.compressed())
            finite = finite[np.isfinite(finite)]
            lower, upper = value_range
            if (
                finite.size
                and (finite.min() < lower or finite.max() > upper)
            ):
                return "invalid_value_range"
    except (OSError, ValueError):
        return "unreadable_filled"
    return None


def validate_mask(
    path: Path,
    site: Site,
    processing_version: str,
) -> str | None:
    """Return one concise validation reason, or None for a valid raw mask."""
    if not path.is_file():
        return "missing_mask"
    grid = GridSpec.for_site(site, 0.05)
    try:
        with rasterio.open(path) as source:
            values = source.read(1)
            if (
                source.shape != grid.shape
                or source.crs is None
                or source.crs.to_epsg() != 4326
                or not source.transform.almost_equals(
                    grid.transform,
                    precision=12,
                )
            ):
                return "invalid_mask_grid"
            if source.count != 1 or source.dtypes != ("uint8",):
                return "invalid_mask_contract"
            if not np.isin(values, (0, 1)).all():
                return "invalid_mask_values"
            if (
                source.tags().get("processing_version")
                != processing_version
            ):
                return "invalid_mask_version"
    except (OSError, ValueError):
        return "unreadable_mask"
    return None


def audit_combination(
    scratch_root: Path,
    site: Site,
    series: str,
    start: date,
    end: date,
) -> dict[str, object]:
    """Audit one site/series inventory and every output it declares."""
    inventory_path = (
        scratch_root
        / "inventory"
        / "smadi_inputs"
        / (
            f"{series}_{site.site_id}_{start:%Y%m%d}_"
            f"{end:%Y%m%d}_0p05.csv"
        )
    )
    rows = read_inventory(inventory_path)
    expected_dates = raw_dates(
        scratch_root,
        series,
        site.site_id,
        start,
        end,
    )
    represented = Counter(row.get("date", "") for row in rows)
    reasons = Counter()
    if not rows:
        reasons["missing_inventory"] += 1
    missing_dates = expected_dates - set(represented)
    unexpected_dates = set(represented) - expected_dates
    duplicate_dates = sum(count - 1 for count in represented.values() if count > 1)
    if missing_dates:
        reasons["missing_dates"] += len(missing_dates)
    if unexpected_dates:
        reasons["unexpected_dates"] += len(unexpected_dates)
    if duplicate_dates:
        reasons["duplicate_dates"] += duplicate_dates

    lower, upper, band_name = SERIES_RANGES[series]
    processing_version = PROCESSING_VERSIONS.get(
        series,
        DEFAULT_PROCESSING_VERSION,
    )
    for row in rows:
        if row.get("status") not in ALLOWED_STATUSES:
            reasons["invalid_status"] += 1
        if row.get("processing_version") != processing_version:
            reasons["invalid_inventory_version"] += 1
        if series in {"modis_lst", "modis_ndvi"}:
            try:
                window_size = int(row.get("window_size", "0"))
                minimum_valid = int(row.get("minimum_valid", "0"))
            except ValueError:
                window_size = 0
                minimum_valid = 0
            if window_size != 31:
                reasons["invalid_window_size"] += 1
            if minimum_valid != 5:
                reasons["invalid_minimum_valid"] += 1
            if row.get("window_basis") != "calendar_days":
                reasons["invalid_window_basis"] += 1
        try:
            resolution = float(row.get("target_resolution", "nan"))
        except ValueError:
            resolution = np.nan
        if resolution != 0.05:
            reasons["invalid_inventory_resolution"] += 1
        raster_reason = validate_raster(
            Path(row.get("filled_path", "")),
            site,
            (lower, upper),
            band_name,
            processing_version,
        )
        if raster_reason is not None:
            reasons[raster_reason] += 1
        mask_reason = validate_mask(
            Path(row.get("mask_path", "")),
            site,
            processing_version,
        )
        if mask_reason is not None:
            reasons[mask_reason] += 1

    message = "ok" if not reasons else ";".join(
        f"{reason}={count}"
        for reason, count in sorted(reasons.items())
    )
    return {
        "site_id": site.site_id,
        "series": series,
        "expected_rows": len(expected_dates),
        "inventory_rows": len(rows),
        "status": "passed" if not reasons else "failed",
        "message": message,
        "processing_version": processing_version,
    }


def parse_args() -> argparse.Namespace:
    """Parse the NDVI-source scope for the native-input audit."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site-id", help="one site; without it all sites of the table")
    parser.add_argument(
        "--ndvi-source",
        choices=("modis", "viirs", "all"),
        default="all",
    )
    return parser.parse_args()


def main() -> int:
    """Run every native 5 km SMADI-input audit."""
    args = parse_args()
    config = load_config(CONFIG_PATH)
    scratch_root = Path(config["paths"]["scratch_root"])
    sites = select_sites(config, args.site_id)
    start = date.fromisoformat(str(config["dates"]["download_start"]))
    end = date.fromisoformat(str(config["dates"]["download_end"]))
    ndvi_series = {
        "modis": ["modis_ndvi"],
        "viirs": ["viirs_ndvi"],
        "all": ["modis_ndvi", "viirs_ndvi"],
    }[args.ndvi_source]
    audit_series = ["modis_lst", *ndvi_series]
    rows = [
        audit_combination(
            scratch_root,
            site,
            series,
            start,
            end,
        )
        for series in audit_series
        for site in sites
    ]
    suffix = "" if args.site_id is None else f"_{args.site_id}"
    output_path = (
        Path(config["paths"]["result_root"])
        / f"smadi_input_audit{suffix}.csv"
    )
    atomic_write_csv(
        rows,
        output_path,
        [
            "site_id",
            "series",
            "expected_rows",
            "inventory_rows",
            "status",
            "message",
            "processing_version",
        ],
    )
    failures = sum(row["status"] == "failed" for row in rows)
    print(
        f"SMADI-input audit: {failures} failed combination(s); "
        f"report={output_path}"
    )
    return 1 if failures else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)
