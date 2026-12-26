#!/usr/bin/env python3
"""
Script: step2.3_prepare_tower_data.py
Objective: Extract daily tower soil moisture, radiometric LST, and evapotranspiration inputs at 10:00 local solar time.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-06-20
Last updated: 2026-12-25
Inputs: FLUXNET archives (pipeline/fluxnet), ERA5-Land tables (step 1.3), and monthly emissivity from config/emissivity_monthly.csv, from rasters, or from the option --emissivity.
Outputs: <scratch_root>/prepared/fluxnet/<site>_tower_daily.csv and <scratch_root>/prepared/fluxnet/emissivity_<site>.csv
Usage: python pipeline/global/step2.3_prepare_tower_data.py [--site-id US-Mo3] [--emissivity 0.97]
Dependencies: numpy, pyyaml, rasterio
"""

from __future__ import annotations

import argparse
import csv
from datetime import date, datetime, timedelta, timezone
import math
from pathlib import Path
import re
import sys
import zipfile

import numpy as np
import rasterio

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "functions"))

from global_common import (  # noqa: E402
    Site,
    atomic_write_csv,
    load_config,
    local_solar_target_utc,
    select_sites,
    step_path,
)


CONFIG_PATH = ROOT / "workflow_config.yaml"
EMISSIVITY_TABLE = ROOT / "config" / "emissivity_monthly.csv"
EMISSIVITY_COLUMNS = ["site_id", "month", "emissivity", "n_years"]
STEFAN_BOLTZMANN = 5.670374e-8
MISSING_VALUE = -9999.0
OUTPUT_COLUMNS = [
    "date",
    "site_id",
    "target_time_utc",
    "observed_time_utc",
    "time_difference_minutes",
    "tower_sm",
    "tower_sm_channel",
    "lw_in",
    "lw_in_qc",
    "lw_out",
    "emissivity",
    "tower_lst",
    "actual_le",
    "actual_le_source",
    "le_f_mds_qc",
    "h_f_mds",
    "h_f_mds_qc",
    "netrad_fluxnet",
    "netrad_era5",
    "netrad",
    "netrad_source",
    "g_f_mds",
    "g_f_mds_qc",
    "ta_f",
    "ta_f_qc",
    "vpd_f",
    "vpd_f_qc",
    "pa_f",
    "pa_f_qc",
    "ws_f",
    "ws_f_qc",
    "rh",
    "p_f",
    "p_f_qc",
    "sw_in_f",
    "sw_in_f_qc",
    "sw_out",
]
VARIABLE_MAP = {
    "lw_in": "LW_IN_F",
    "lw_in_qc": "LW_IN_F_QC",
    "lw_out": "LW_OUT",
    "le_f_mds_qc": "LE_F_MDS_QC",
    "h_f_mds": "H_F_MDS",
    "h_f_mds_qc": "H_F_MDS_QC",
    "netrad_fluxnet": "NETRAD",
    "g_f_mds": "G_F_MDS",
    "g_f_mds_qc": "G_F_MDS_QC",
    "ta_f": "TA_F",
    "ta_f_qc": "TA_F_QC",
    "vpd_f": "VPD_F",
    "vpd_f_qc": "VPD_F_QC",
    "pa_f": "PA_F",
    "pa_f_qc": "PA_F_QC",
    "ws_f": "WS_F",
    "ws_f_qc": "WS_F_QC",
    "rh": "RH",
    "p_f": "P_F",
    "p_f_qc": "P_F_QC",
    "sw_in_f": "SW_IN_F",
    "sw_in_f_qc": "SW_IN_F_QC",
    "sw_out": "SW_OUT",
}


def finite_float(value: object) -> float:
    """Convert FLUXNET numeric text to a finite value or NaN."""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return math.nan
    if not math.isfinite(number) or number <= -9990:
        return math.nan
    return number


def radiometric_lst(
    lw_out: float,
    lw_in: float,
    emissivity: float,
) -> float:
    """Calculate radiometric land-surface temperature in kelvin."""
    values = [lw_out, lw_in, emissivity]
    if not all(math.isfinite(finite_float(value)) for value in values):
        return math.nan
    emitted = float(lw_out) - (1.0 - float(emissivity)) * float(lw_in)
    denominator = STEFAN_BOLTZMANN * float(emissivity)
    if emitted <= 0 or denominator <= 0:
        return math.nan
    return (emitted / denominator) ** 0.25


def select_tower_sm(
    row: dict,
    channels: list[str],
) -> tuple[float, str]:
    """Return the first finite soil-moisture channel."""
    for channel in channels:
        value = finite_float(row.get(channel))
        if math.isfinite(value):
            return value, channel
    return math.nan, ""


def select_actual_le(row: dict) -> tuple[float, str]:
    """Prefer corrected LE, then MDS LE with QC 0 or 1."""
    corrected = finite_float(row.get("LE_CORR"))
    if math.isfinite(corrected):
        return corrected, "LE_CORR"
    le_mds = finite_float(row.get("LE_F_MDS"))
    qc = finite_float(row.get("LE_F_MDS_QC"))
    if math.isfinite(le_mds) and qc in {0.0, 1.0}:
        return le_mds, "LE_F_MDS"
    return math.nan, ""


def fluxnet_local_to_utc(
    timestamp: str,
    standard_utc_offset_hours: float,
) -> datetime:
    """Convert a FLUXNET local-standard timestamp to UTC."""
    local = datetime.strptime(timestamp, "%Y%m%d%H%M")
    return (
        local
        - timedelta(hours=standard_utc_offset_hours)
    ).replace(tzinfo=timezone.utc)


def solar_time_difference_minutes(
    observed: datetime,
    target: datetime,
) -> float:
    """Return absolute temporal distance in minutes."""
    return abs((observed - target).total_seconds()) / 60.0


def extract_emissivity(emissivity_root: Path, site: Site) -> list[dict]:
    """Calculate the median emissivity of one site for each month over 2003-2016."""
    rows = []
    for month in range(1, 13):
        values = []
        pattern = f"global_emis_broadband_*{month:02d}01.tif"
        for path in sorted(emissivity_root.glob(pattern)):
            match = re.search(r"_(\d{4})(\d{2})01\.tif$", path.name)
            if match is None or not 2003 <= int(match.group(1)) <= 2016:
                continue
            with rasterio.open(path) as source:
                value = float(
                    next(source.sample([(site.lon, site.lat)]))[0]
                )
            if math.isfinite(value) and 0.8 <= value <= 1.0:
                values.append(value)
        if len(values) < 10:
            raise ValueError(
                f"{site.site_id} month {month} has only "
                f"{len(values)} emissivity years."
            )
        rows.append(
            {
                "site_id": site.site_id,
                "month": month,
                "emissivity": float(np.median(values)),
                "n_years": len(values),
            }
        )
    return rows


def site_emissivity(
    config: dict,
    site: Site,
    table: list[dict],
    constant: float | None,
) -> list[dict]:
    """Take twelve monthly values from the option, the table, or the rasters, in this order."""
    if constant is not None:
        if not 0.8 <= constant <= 1.0:
            raise ValueError("--emissivity must lie between 0.8 and 1.")
        return [
            {
                "site_id": site.site_id,
                "month": month,
                "emissivity": constant,
                "n_years": "",
            }
            for month in range(1, 13)
        ]
    rows = [row for row in table if row["site_id"] == site.site_id]
    if rows:
        if {int(row["month"]) for row in rows} != set(range(1, 13)):
            raise ValueError(
                f"{site.site_id} needs twelve monthly rows in {EMISSIVITY_TABLE}."
            )
        return rows
    try:
        emissivity_root = step_path(config, "emissivity_root")
    except ValueError as error:
        raise ValueError(
            f"No emissivity for {site.site_id}. Add twelve rows to {EMISSIVITY_TABLE}, "
            "enter paths.emissivity_root in the paths file, or give one value with "
            "--emissivity, for example 0.97."
        ) from error
    return extract_emissivity(emissivity_root, site)


def find_fluxnet_archive(raw_root: Path, site_id: str) -> Path:
    """Find the one archive of a site below the folder of the FLUXNET archives."""
    matches = list(raw_root.rglob(f"*_{site_id}_FLUXNET_*.zip"))
    if len(matches) != 1:
        raise FileNotFoundError(
            f"Expected one FLUXNET archive for {site_id} below {raw_root}; "
            f"found {len(matches)}. pipeline/fluxnet/step1.1_download_fluxnet.py "
            "downloads it."
        )
    return matches[0]


def sub_daily_member(archive: Path) -> str:
    """Return the archive member with the half-hourly (HH) or hourly (HR) FLUXMET data."""
    with zipfile.ZipFile(archive) as bundle:
        matches = [
            name
            for name in bundle.namelist()
            if re.search(r"FLUXMET_H[HR]_", Path(name).name) and name.endswith(".csv")
        ]
    if len(matches) != 1:
        raise ValueError(
            f"Expected one FLUXMET_HH or FLUXMET_HR member in {archive}; "
            f"found {len(matches)}."
        )
    return matches[0]


def emissivity_lookup(rows: list[dict]) -> dict[tuple[str, int], float]:
    """Index monthly emissivity rows."""
    return {
        (row["site_id"], int(row["month"])): float(row["emissivity"])
        for row in rows
    }


def load_era5_netrad(
    era5_root: Path,
    site_id: str,
) -> dict[str, float]:
    """Read and reconcile all ERA5-Land daily tables for one site."""
    values = {}
    paths = sorted(
        (era5_root / site_id).rglob(
            f"era5_netrad_{site_id}_*.csv"
        )
    )
    if not paths:
        raise FileNotFoundError(
            f"No ERA5-Land net-radiation tables found for {site_id}."
        )
    for path in paths:
        with path.open(newline="", encoding="utf-8-sig") as handle:
            for row in csv.DictReader(handle):
                day = row.get("date", "")
                value = finite_float(row.get("netrad_w_m2"))
                if not day or not math.isfinite(value):
                    continue
                previous = values.get(day)
                if (
                    previous is not None
                    and not math.isclose(
                        previous,
                        value,
                        rel_tol=0.0,
                        abs_tol=1.0e-6,
                    )
                ):
                    raise ValueError(
                        f"Conflicting ERA5-Land values for "
                        f"{site_id}/{day}."
                    )
                values[day] = value
    return values


def attach_era5_netrad(
    records: list[dict],
    era5_by_date: dict[str, float],
    required_start: date,
    required_end: date,
) -> list[dict]:
    """Use ERA5-Land consistently while retaining FLUXNET NETRAD."""
    enriched = []
    missing = []
    for record in records:
        output = dict(record)
        day = date.fromisoformat(str(record["date"]))
        era5_value = finite_float(era5_by_date.get(day.isoformat()))
        if (
            required_start <= day <= required_end
            and not math.isfinite(era5_value)
        ):
            missing.append(day.isoformat())
        output["netrad_era5"] = era5_value
        output["netrad"] = era5_value
        output["netrad_source"] = (
            "ERA5_LAND" if math.isfinite(era5_value) else ""
        )
        enriched.append(output)
    if missing:
        raise ValueError(
            "Missing ERA5-Land net radiation for "
            f"{len(missing)} tower date(s); first={missing[0]}."
        )
    return enriched


def read_daily_records(
    archive: Path,
    site_id: str,
    longitude: float,
    standard_utc_offset_hours: float,
    maximum_minutes: float,
    emissivity_by_month: dict[tuple[str, int], float],
) -> list[dict]:
    """Stream half-hourly records and retain nearest local-solar observations."""
    member = sub_daily_member(archive)
    best: dict[str, tuple[float, dict, datetime, datetime]] = {}
    with zipfile.ZipFile(archive) as bundle:
        with bundle.open(member) as raw:
            text = (
                line.decode("utf-8-sig")
                for line in raw
            )
            reader = csv.DictReader(text)
            for row in reader:
                timestamp = row.get("TIMESTAMP_START", "")
                if len(timestamp) != 12:
                    continue
                observed = fluxnet_local_to_utc(
                    timestamp,
                    standard_utc_offset_hours,
                )
                local_date = datetime.strptime(
                    timestamp[:8],
                    "%Y%m%d",
                ).date()
                target = local_solar_target_utc(local_date, longitude)
                difference = solar_time_difference_minutes(observed, target)
                day_key = local_date.isoformat()
                if difference <= maximum_minutes and (
                    day_key not in best or difference < best[day_key][0]
                ):
                    best[day_key] = (difference, row, observed, target)

    records = []
    for day_key in sorted(best):
        difference, row, observed, target = best[day_key]
        swc_channels = sorted(
            (
                name
                for name in row
                if re.fullmatch(r"SWC_F_MDS(?:_\d+)?", name)
            ),
            key=lambda name: (
                0 if name == "SWC_F_MDS" else int(name.rsplit("_", 1)[1])
            ),
        )
        tower_sm, tower_sm_channel = select_tower_sm(row, swc_channels)
        actual_le, actual_le_source = select_actual_le(row)
        emissivity = emissivity_by_month[
            (site_id, int(day_key[5:7]))
        ]
        output = {
            "date": day_key,
            "site_id": site_id,
            "target_time_utc": target.isoformat(),
            "observed_time_utc": observed.isoformat(),
            "time_difference_minutes": difference,
            "tower_sm": tower_sm,
            "tower_sm_channel": tower_sm_channel,
            "emissivity": emissivity,
            "actual_le": actual_le,
            "actual_le_source": actual_le_source,
        }
        for output_name, source_name in VARIABLE_MAP.items():
            output[output_name] = finite_float(row.get(source_name))
        output["tower_lst"] = radiometric_lst(
            output["lw_out"],
            output["lw_in"],
            emissivity,
        )
        records.append(output)
    return records


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site-id", help="one site; without it all sites of the table")
    parser.add_argument(
        "--emissivity",
        type=float,
        help="one broadband emissivity for all months, instead of monthly values",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    config = load_config(CONFIG_PATH)
    sites = select_sites(config, args.site_id, needs="utc_offset_hours")
    without_offset = [site.site_id for site in sites if site.utc_offset_hours is None]
    if without_offset:
        raise ValueError(
            f"{', '.join(without_offset)}: enter utc_offset_hours in the site table, the "
            "standard time of the tower minus UTC. FLUXNET time stamps are in standard time."
        )
    with EMISSIVITY_TABLE.open(newline="", encoding="utf-8-sig") as handle:
        emissivity_table = list(csv.DictReader(handle))
    scratch_root = Path(config["paths"]["scratch_root"])
    output_root = scratch_root / "prepared" / "fluxnet"
    combined = []
    for site in sites:
        archive = find_fluxnet_archive(Path(config["paths"]["fluxnet_root"]), site.site_id)
        emissivity_rows = site_emissivity(config, site, emissivity_table, args.emissivity)
        atomic_write_csv(
            emissivity_rows,
            output_root / f"emissivity_{site.site_id}.csv",
            EMISSIVITY_COLUMNS,
        )
        records = read_daily_records(
            archive,
            site.site_id,
            site.lon,
            site.utc_offset_hours,
            float(config["fluxnet"]["max_tower_time_difference_minutes"]),
            emissivity_lookup(emissivity_rows),
        )
        records = attach_era5_netrad(
            records,
            load_era5_netrad(scratch_root / "raw" / "gee" / "era5_netrad", site.site_id),
            required_start=date.fromisoformat(str(config["dates"]["download_start"])),
            required_end=date.fromisoformat(str(config["dates"]["download_end"])),
        )
        site_path = output_root / f"{site.site_id}_tower_daily.csv"
        atomic_write_csv(records, site_path, OUTPUT_COLUMNS)
        combined.extend(records)
        print(f"{site.site_id}: {len(records)} daily tower records in {site_path}")
    if args.site_id is None:
        combined_path = output_root / "tower_daily_all_sites.csv"
        atomic_write_csv(combined, combined_path, OUTPUT_COLUMNS)
        print(f"Combined tower table: {combined_path}")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)
