#!/usr/bin/env python3
"""
Script: 04_prepare_fluxnet.py
Objective: Extract tower variables, radiometric LST, soil moisture, and ERA5-Land-supported ET inputs.
Author: Yi Yu, OpenAI Codex
Created: 2026-06-20
Last updated: 2026-08-25
Inputs: Validated FLUXNET archives, ERA5-Land point tables, and monthly broadband emissivity rasters.
Outputs: Monthly emissivity and daily tower tables with ERA5-Land net-radiation provenance.
Usage: python /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/04_prepare_fluxnet.py [--emissivity-only]
Dependencies: numpy, rasterio, pyyaml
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

from global_common import (
    atomic_write_csv,
    load_config,
    load_sites,
    local_solar_target_utc,
)


ROOT = Path(__file__).resolve().parent
CONFIG_PATH = ROOT / "workflow_config.yaml"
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


def extract_emissivity(
    config: dict,
    output_path: Path,
) -> list[dict]:
    """Calculate site-month emissivity medians over 2003-2016."""
    sites = load_sites(Path(config["paths"]["source_site_csv"]))
    emissivity_root = Path(config["paths"]["emissivity_root"])
    rows = []
    for site in sites:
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
    atomic_write_csv(
        rows,
        output_path,
        ["site_id", "month", "emissivity", "n_years"],
    )
    return rows


def find_fluxnet_archive(raw_root: Path, site_id: str) -> Path:
    """Find the one validated archive for a site."""
    matches = list(raw_root.rglob(f"*_{site_id}_FLUXNET_*.zip"))
    if len(matches) != 1:
        raise FileNotFoundError(
            f"Expected one FLUXNET archive for {site_id}; "
            f"found {len(matches)}."
        )
    return matches[0]


def half_hourly_member(archive: Path) -> str:
    """Return the archive member containing half-hourly FLUXMET data."""
    with zipfile.ZipFile(archive) as bundle:
        matches = [
            name
            for name in bundle.namelist()
            if "FLUXMET_HH_" in Path(name).name and name.endswith(".csv")
        ]
    if len(matches) != 1:
        raise ValueError(
            f"Expected one FLUXMET_HH member in {archive}; "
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
    member = half_hourly_member(archive)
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
    parser.add_argument("--emissivity-only", action="store_true")
    parser.add_argument("--site-id")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    config = load_config(CONFIG_PATH)
    emissivity_path = ROOT / "config" / "emissivity_monthly.csv"
    if emissivity_path.exists():
        with emissivity_path.open(
            newline="",
            encoding="utf-8-sig",
        ) as handle:
            emissivity_rows = list(csv.DictReader(handle))
    else:
        emissivity_rows = extract_emissivity(config, emissivity_path)
    print(f"Monthly emissivity: {emissivity_path}")
    if args.emissivity_only:
        return 0

    sites = load_sites(Path(config["paths"]["source_site_csv"]))
    if args.site_id:
        sites = [site for site in sites if site.site_id == args.site_id]
        if not sites:
            raise ValueError(f"Unknown site ID: {args.site_id}")
    raw_root = (
        Path(config["paths"]["scratch_root"])
        / "raw"
        / "fluxnet"
        / "downloads"
    )
    era5_root = (
        Path(config["paths"]["scratch_root"])
        / "raw"
        / "gee"
        / "era5_netrad"
    )
    output_root = (
        Path(config["paths"]["scratch_root"])
        / "prepared"
        / "fluxnet"
    )
    offsets = config["fluxnet"]["standard_utc_offset_hours"]
    lookup = emissivity_lookup(emissivity_rows)
    combined = []
    for site in sites:
        archive = find_fluxnet_archive(raw_root, site.site_id)
        records = read_daily_records(
            archive,
            site.site_id,
            site.lon,
            float(offsets[site.site_id]),
            float(
                config["fluxnet"][
                    "max_tower_time_difference_minutes"
                ]
            ),
            lookup,
        )
        records = attach_era5_netrad(
            records,
            load_era5_netrad(era5_root, site.site_id),
            required_start=date.fromisoformat(
                str(config["dates"]["download_start"])
            ),
            required_end=date.fromisoformat(
                str(config["dates"]["download_end"])
            ),
        )
        site_path = output_root / f"{site.site_id}_tower_daily.csv"
        atomic_write_csv(records, site_path, OUTPUT_COLUMNS)
        combined.extend(records)
        print(f"{site.site_id}: {len(records)} daily tower records")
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
