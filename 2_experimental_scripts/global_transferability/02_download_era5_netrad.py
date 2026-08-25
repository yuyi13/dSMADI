#!/usr/bin/env python3
"""
Script: 02_download_era5_netrad.py
Objective: Extract daily ERA5-Land net radiation at each tower's 10:00 local-solar target through Earth Engine.
Author: Yi Yu, OpenAI Codex
Created: 2026-07-26
Last updated: 2026-08-25
Inputs: Workflow YAML, site ID, date interval or year, and an authenticated Earth Engine project.
Outputs: Per-site/year ERA5-Land point CSVs and daily raw-inventory CSV files.
Usage: python /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/02_download_era5_netrad.py --site-id CH-Oe2 --year 2020
Dependencies: earthengine-api, pyyaml, Python standard library
"""

from __future__ import annotations

import argparse
import csv
from datetime import date, datetime, timedelta, timezone
import math
from pathlib import Path
import sys
import time

import ee

from global_common import (
    DOWNLOAD_END,
    DOWNLOAD_START,
    atomic_write_csv,
    dates_for_year,
    get_site,
    load_config,
    local_solar_target_utc,
)


ROOT = Path(__file__).resolve().parent
CONFIG_PATH = ROOT / "workflow_config.yaml"
PROCESSING_VERSION = "era5_land_hourly_netrad_v1"
DATASET_ID = "ECMWF/ERA5_LAND/HOURLY"
SOLAR_BAND = "surface_net_solar_radiation_hourly"
THERMAL_BAND = "surface_net_thermal_radiation_hourly"
DATA_FIELDS = [
    "site_id",
    "date",
    "target_time_utc",
    "era5_interval_end_utc",
    "surface_net_solar_radiation_j_m2",
    "surface_net_thermal_radiation_j_m2",
    "netrad_w_m2",
    "dataset_id",
    "scale_m",
    "processing_version",
]
INVENTORY_FIELDS = [
    "site_id",
    "product",
    "date",
    "scene_id",
    "time_utc",
    "spacecraft",
    "intermediate_path",
    "moderate_path",
    "fusion_path",
    "native_path",
    "status",
    "message",
    "valid_fraction",
    "processing_version",
]


def era5_interval_end_utc(target: datetime) -> datetime:
    """Return the ERA5 validity hour ending the interval containing target."""
    if target.tzinfo is None:
        raise ValueError("Target timestamp must be timezone-aware.")
    target = target.astimezone(timezone.utc)
    hour = target.replace(minute=0, second=0, microsecond=0)
    if target != hour:
        hour += timedelta(hours=1)
    return hour


def net_radiation_w_m2(
    solar_j_m2: float,
    thermal_j_m2: float,
) -> float:
    """Convert two one-hour accumulated net-radiation terms to mean flux."""
    if not (
        math.isfinite(float(solar_j_m2))
        and math.isfinite(float(thermal_j_m2))
    ):
        return math.nan
    return (float(solar_j_m2) + float(thermal_j_m2)) / 3600.0


def table_row(
    site_id: str,
    day: date,
    target: datetime,
    interval_end: datetime,
    solar_j_m2: float,
    thermal_j_m2: float,
    scale_m: int = 11132,
) -> dict:
    """Build one provenance-rich daily point record."""
    return {
        "site_id": site_id,
        "date": day.isoformat(),
        "target_time_utc": target.isoformat(),
        "era5_interval_end_utc": interval_end.isoformat(),
        "surface_net_solar_radiation_j_m2": solar_j_m2,
        "surface_net_thermal_radiation_j_m2": thermal_j_m2,
        "netrad_w_m2": net_radiation_w_m2(
            solar_j_m2,
            thermal_j_m2,
        ),
        "dataset_id": DATASET_ID,
        "scale_m": scale_m,
        "processing_version": PROCESSING_VERSION,
    }


def read_daily_table(path: Path) -> list[dict]:
    """Read an existing ERA5-Land daily table."""
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def validate_daily_table(
    path: Path,
    expected_days: set[date],
) -> tuple[bool, str]:
    """Require exact dates, finite fluxes, and current processing metadata."""
    if not path.exists():
        return False, "missing"
    try:
        rows = read_daily_table(path)
    except (OSError, csv.Error):
        return False, "unreadable"
    dates = [row.get("date", "") for row in rows]
    if (
        len(dates) != len(set(dates))
        or set(dates) != {day.isoformat() for day in expected_days}
    ):
        return False, "date_coverage"
    for row in rows:
        if (
            row.get("dataset_id") != DATASET_ID
            or row.get("processing_version") != PROCESSING_VERSION
        ):
            return False, "metadata"
        try:
            value = float(row.get("netrad_w_m2", "nan"))
        except ValueError:
            return False, "netrad"
        if not math.isfinite(value):
            return False, "netrad"
    return True, "ok"


def _get_info_with_retries(
    value,
    retries: int,
) -> dict:
    """Evaluate one small yearly point collection with exponential backoff."""
    try:
        return value.getInfo()
    except Exception:
        if retries <= 0:
            raise
        time.sleep(2 ** min(6, retries))
        return _get_info_with_retries(value, retries - 1)


def extract_era5_rows(
    site,
    days: list[date],
    scale_m: int,
    retries: int,
) -> list[dict]:
    """Extract one hourly interval for every requested local-solar day."""
    if not days:
        return []
    requests = [
        (
            day,
            local_solar_target_utc(day, site.lon),
        )
        for day in days
    ]
    requests = [
        (day, target, era5_interval_end_utc(target))
        for day, target in requests
    ]
    interval_hours = {interval.hour for _, _, interval in requests}
    if len(interval_hours) != 1:
        raise ValueError("ERA5 interval hour unexpectedly varies by date.")
    first_interval = min(interval for _, _, interval in requests)
    last_interval = max(interval for _, _, interval in requests)
    hour = next(iter(interval_hours))
    collection = (
        ee.ImageCollection(DATASET_ID)
        .filterDate(
            first_interval.isoformat(),
            (last_interval + timedelta(minutes=1)).isoformat(),
        )
        .filter(ee.Filter.calendarRange(hour, hour, "hour"))
        .select([SOLAR_BAND, THERMAL_BAND])
    )
    point = ee.Geometry.Point([site.lon, site.lat])
    def sample_image(image):
        sampled = image.reduceRegion(
            reducer=ee.Reducer.first(),
            geometry=point,
            scale=scale_m,
            bestEffort=False,
            maxPixels=10000,
        )
        return image.set(
            {
                "sample_time_millis": image.date().millis(),
                "sample_solar_j_m2": sampled.get(SOLAR_BAND),
                "sample_thermal_j_m2": sampled.get(THERMAL_BAND),
            }
        )

    sampled_collection = collection.map(sample_image)
    response = _get_info_with_retries(
        ee.Dictionary(
            {
                "time_millis": sampled_collection.aggregate_array(
                    "sample_time_millis"
                ),
                "solar_j_m2": sampled_collection.aggregate_array(
                    "sample_solar_j_m2"
                ),
                "thermal_j_m2": sampled_collection.aggregate_array(
                    "sample_thermal_j_m2"
                ),
            }
        ),
        retries,
    )
    values_by_time = {}
    for time_millis, solar, thermal in zip(
        response.get("time_millis", []),
        response.get("solar_j_m2", []),
        response.get("thermal_j_m2", []),
        strict=True,
    ):
        if time_millis is not None:
            values_by_time[int(time_millis)] = {
                "solar_j_m2": solar,
                "thermal_j_m2": thermal,
            }

    rows = []
    for day, target, interval_end in requests:
        key = int(interval_end.timestamp() * 1000)
        properties = values_by_time.get(key, {})
        solar = properties.get("solar_j_m2")
        thermal = properties.get("thermal_j_m2")
        solar = math.nan if solar is None else float(solar)
        thermal = math.nan if thermal is None else float(thermal)
        rows.append(
            table_row(
                site_id=site.site_id,
                day=day,
                target=target,
                interval_end=interval_end,
                solar_j_m2=solar,
                thermal_j_m2=thermal,
                scale_m=scale_m,
            )
        )
    return rows


def inventory_rows(
    rows: list[dict],
    table_path: Path,
    reused: bool,
) -> list[dict]:
    """Represent every requested date in the standard raw inventory."""
    inventory = []
    for row in rows:
        value = float(row["netrad_w_m2"])
        available = math.isfinite(value)
        inventory.append(
            {
                "site_id": row["site_id"],
                "product": "era5_netrad",
                "date": row["date"],
                "scene_id": "",
                "time_utc": row["era5_interval_end_utc"],
                "spacecraft": "",
                "intermediate_path": "",
                "moderate_path": "",
                "fusion_path": "",
                "native_path": str(table_path) if available else "",
                "status": (
                    "skipped_valid"
                    if available and reused
                    else "downloaded"
                    if available
                    else "missing_source"
                ),
                "message": "ok" if available else "no_finite_point_value",
                "valid_fraction": 1.0 if available else 0.0,
                "processing_version": PROCESSING_VERSION,
            }
        )
    return inventory


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site-id", required=True)
    parser.add_argument("--year", type=int)
    parser.add_argument("--start-date", type=date.fromisoformat)
    parser.add_argument("--end-date", type=date.fromisoformat)
    parser.add_argument("--gee-project")
    parser.add_argument("--overwrite", action="store_true")
    return parser.parse_args()


def requested_days(args: argparse.Namespace) -> list[date]:
    """Resolve and validate one clipped year or explicit date interval."""
    if args.year is not None:
        if args.start_date is not None or args.end_date is not None:
            raise ValueError("--year cannot be combined with date bounds.")
        days = dates_for_year(args.year)
    else:
        if args.start_date is None or args.end_date is None:
            raise ValueError("Provide --year or both date bounds.")
        if args.start_date > args.end_date:
            raise ValueError("--start-date must not follow --end-date.")
        start = max(args.start_date, DOWNLOAD_START)
        end = min(args.end_date, DOWNLOAD_END)
        days = (
            [
                start + timedelta(days=offset)
                for offset in range((end - start).days + 1)
            ]
            if start <= end
            else []
        )
    if not days:
        raise ValueError("Requested interval does not overlap the buffer.")
    return days


def main() -> int:
    args = parse_args()
    config = load_config(CONFIG_PATH)
    site = get_site(
        Path(config["paths"]["source_site_csv"]),
        args.site_id,
    )
    days = requested_days(args)
    project = args.gee_project or config["earth_engine"]["project"]
    ee.Initialize(project=project)
    scale_m = int(config["era5_netrad"]["scale_m"])
    retries = int(config["earth_engine"]["retries"])
    scratch_root = Path(config["paths"]["scratch_root"])
    period_label = (
        str(args.year)
        if args.year is not None
        else f"{days[0]:%Y%m%d}_{days[-1]:%Y%m%d}"
    )
    table_path = (
        scratch_root
        / "raw"
        / "gee"
        / "era5_netrad"
        / site.site_id
        / f"{days[0]:%Y}"
        / f"era5_netrad_{site.site_id}_{period_label}.csv"
    )
    valid, _ = validate_daily_table(table_path, set(days))
    reused = valid and not args.overwrite
    if reused:
        rows = read_daily_table(table_path)
    else:
        rows = extract_era5_rows(site, days, scale_m, retries)
        atomic_write_csv(rows, table_path, DATA_FIELDS)
    inventory = inventory_rows(rows, table_path, reused)
    inventory_path = (
        scratch_root
        / "inventory"
        / "raw"
        / f"era5_netrad_{site.site_id}_{period_label}.csv"
    )
    atomic_write_csv(inventory, inventory_path, INVENTORY_FIELDS)
    failures = sum(row["status"] == "missing_source" for row in inventory)
    print(
        f"ERA5-Land {site.site_id} {days[0]} to {days[-1]}: "
        f"{len(rows)} rows, missing={failures}; table={table_path}"
    )
    return 1 if failures else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, ValueError, ee.EEException) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)
