#!/usr/bin/env python3
"""
Script: pilot_sg31_min11_sg3m.py
Objective: Evaluate MODIS SG31 with eleven observations and Landsat centred three-month SG support for CH-Oe2 and US-Mo3.
Author: Yi Yu, OpenAI Codex
Created: 2026-08-23
Last updated: 2026-08-25
Inputs: Raw and current SG MODIS/Landsat LST rasters, fusion inventories, current 5 km display windows, and current fused LST rasters.
Outputs: Daily, scene, annual, holdout, and fusion-support CSVs plus publication-quality diagnostic figures.
Usage: python /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/pilot_sg31_min11_sg3m.py
Dependencies: numpy, pandas, numba, matplotlib, rasterio, pyproj
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import dataclass
from datetime import date, timedelta
from pathlib import Path
import re
import sys

import matplotlib

matplotlib.use("Agg")

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd


PROJECT_ROOT = Path("/g/data/ym05/agri_drought")
CODE_ROOT = Path(
    "/g/data/ym05/github/yuyi13/dSMADI/"
    "2_experimental_scripts/global_transferability"
)
if str(CODE_ROOT) not in sys.path:
    sys.path.insert(0, str(CODE_ROOT))

from fusion_common import sg_fill_center  # noqa: E402
from pilot_sg31_and_search_windows import (  # noqa: E402
    CURRENT_WINDOW_PATH,
    EVENTS,
    LST_RANGE,
    SCRATCH_ROOT,
    current_chip_grid,
    date_sequence,
    finite_mask,
    fused_path,
    landsat_sg_path,
    load_fusion_inventory,
    raw_modis_path,
    read_values,
    sg17_modis_path,
)


DEFAULT_OUTPUT_DIR = (
    PROJECT_ROOT
    / "global_transferability"
    / "evaluation"
    / "modis"
    / "sg31_min11_sg3m_pilot"
)
DEFAULT_FIGURE_DIR = PROJECT_ROOT / "figures" / "global_transferability"

MODIS_SG17_HALF_WINDOW = 8
MODIS_SG31_HALF_WINDOW = 15
MODIS_SG17_MIN_VALID = 5
MODIS_SG31_MIN_VALID_EXPLORATORY = 5
MODIS_SG31_MIN_VALID_PROPOSED = 11
LANDSAT_SG5_HALF_SCENES = 2
LANDSAT_SG_MIN_VALID = 3
LANDSAT_SG3M_HALF_DAYS = 45
PRE_L9_YEARS = tuple(range(2016, 2022))
POST_L9_YEARS = (2022, 2023)
ANALYSIS_YEARS = PRE_L9_YEARS + POST_L9_YEARS

NEJM = {
    "red": "#BC3C29",
    "blue": "#0072B5",
    "orange": "#E18727",
    "green": "#20854E",
    "purple": "#7876B1",
    "slate": "#6F99AD",
    "yellow": "#FFDC91",
    "pink": "#EE4C97",
}

MODIS_STAGES = (
    "raw_mod21",
    "sg17_min5",
    "sg31_min5",
    "sg31_min11",
)
MODIS_LABELS = {
    "raw_mod21": "Raw MOD21",
    "sg17_min5": "SG17, minimum 5 (current)",
    "sg31_min5": "SG31, minimum 5",
    "sg31_min11": "SG31, minimum 11 (proposed)",
}
MODIS_COLOURS = {
    "raw_mod21": NEJM["red"],
    "sg17_min5": NEJM["blue"],
    "sg31_min5": NEJM["orange"],
    "sg31_min11": NEJM["green"],
}

FUSION_SCENARIOS = (
    "current",
    "sg31_min5_sg5",
    "sg31_min5_sg3m",
    "sg31_min11_sg5",
    "sg17_sg3m",
    "sg31_min11_sg3m",
)
FUSION_LABELS = {
    "current": "Current\nSG17 + SG5",
    "sg31_min5_sg5": "Earlier pilot\nSG31(5) + SG5",
    "sg31_min5_sg3m": "Candidate\nSG31(5) + SG3M",
    "sg31_min11_sg5": "MODIS change\nSG31(11) + SG5",
    "sg17_sg3m": "Landsat change\nSG17 + SG3M",
    "sg31_min11_sg3m": "Proposed\nSG31(11) + SG3M",
}


@dataclass(frozen=True)
class LandsatRecord:
    """One target-WRS Landsat LST acquisition."""

    day: date
    scene_id: str
    path: Path
    mission: str


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sites",
        nargs="+",
        choices=sorted(EVENTS),
        default=sorted(EVENTS),
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--figure-dir", type=Path, default=DEFAULT_FIGURE_DIR)
    parser.add_argument("--dpi", type=int, default=300)
    return parser.parse_args()


def configure_plotting() -> None:
    """Apply project figure typography and vector-font settings."""
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 8,
            "axes.titlesize": 9,
            "axes.labelsize": 8,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.fontsize": 7,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def era_for_year(year: int) -> str:
    """Classify full calendar years by actual single/dual-mission availability."""
    return "2016–2021: Landsat 8" if year <= 2021 else "2022–2023: Landsat 8+9"


def clean_lst(values: np.ndarray) -> np.ndarray:
    """Set non-physical finite LST values to NaN."""
    result = values.astype(np.float64, copy=True)
    result[
        np.isfinite(result)
        & ((result < LST_RANGE[0]) | (result > LST_RANGE[1]))
    ] = np.nan
    return result


def discover_landsat_records(site_id: str) -> list[LandsatRecord]:
    """Discover aligned target-WRS Landsat LST acquisitions for one site."""
    root = (
        SCRATCH_ROOT
        / "prepared"
        / "landsat"
        / site_id
        / "lst"
        / "aligned"
    )
    expression = re.compile(
        rf"^lst_{re.escape(site_id)}_(\d{{4}}-\d{{2}}-\d{{2}})_(.+)_0p001\.tif$"
    )
    records = []
    for path in sorted(root.glob(f"lst_{site_id}_*_0p001.tif")):
        match = expression.match(path.name)
        if match is None:
            continue
        scene_id = match.group(2)
        records.append(
            LandsatRecord(
                day=date.fromisoformat(match.group(1)),
                scene_id=scene_id,
                path=path,
                mission="Landsat 9" if "LC09" in scene_id else "Landsat 8",
            )
        )
    identities = {(record.day, record.scene_id) for record in records}
    if len(identities) != len(records):
        raise ValueError(f"Duplicate Landsat acquisition for {site_id}.")
    return sorted(records, key=lambda record: (record.day, record.scene_id))


def calculate_modis_sg31(
    site_id: str,
    centers: set[date],
    grid,
) -> tuple[dict[int, dict[date, np.ndarray]], dict[date, str]]:
    """Calculate centred SG31 for minimum-valid thresholds 5 and 11."""
    raw_cache: dict[date, np.ndarray | None] = {}

    def load_raw(day: date) -> np.ndarray | None:
        if day not in raw_cache:
            path = raw_modis_path(site_id, day)
            raw_cache[day] = (
                clean_lst(read_values(path, grid)) if path.exists() else None
            )
        return raw_cache[day]

    results = {
        MODIS_SG31_MIN_VALID_EXPLORATORY: {},
        MODIS_SG31_MIN_VALID_PROPOSED: {},
    }
    statuses: dict[date, str] = {}
    offsets = np.arange(-15, 16, dtype=np.float64)
    for center in sorted(centers):
        center_values = load_raw(center)
        if center_values is None:
            empty = np.full((grid.height, grid.width), np.nan)
            for threshold in results:
                results[threshold][center] = empty.copy()
            statuses[center] = "missing_center_file"
            continue
        days = [center + timedelta(days=offset) for offset in range(-15, 16)]
        selected = [load_raw(day) for day in days]
        if any(values is None for values in selected):
            for threshold in results:
                results[threshold][center] = center_values.copy()
            statuses[center] = "incomplete_window_copied"
            continue
        stack = np.stack(selected)
        for threshold in results:
            filled, _ = sg_fill_center(
                stack,
                offsets,
                MODIS_SG31_HALF_WINDOW,
                threshold,
                LST_RANGE,
            )
            results[threshold][center] = filled
        statuses[center] = "fillable"
    return results, statuses


def summarize_boolean_stack(
    site_id: str,
    year: int,
    stage: str,
    stack: np.ndarray,
    dates: list[date],
) -> dict[str, object]:
    """Summarize daily and monthly spatial support for one boolean stack."""
    daily = stack.mean(axis=(1, 2))
    months = np.asarray([day.month for day in dates])
    monthly_any = [
        float(stack[months == month].any(axis=0).mean())
        for month in range(1, 13)
    ]
    return {
        "site_id": site_id,
        "year": year,
        "stage": stage,
        "mean_pixel_day_valid_fraction": float(stack.mean()),
        "daily_coverage_p05": float(np.quantile(daily, 0.05)),
        "daily_coverage_median": float(np.median(daily)),
        "days_with_zero_support": int(np.count_nonzero(daily == 0)),
        "days_below_10pct_support": int(np.count_nonzero(daily < 0.10)),
        "monthly_any_support_mean": float(np.mean(monthly_any)),
        "monthly_any_support_min": float(np.min(monthly_any)),
    }


def analyze_modis_site(
    site_id: str,
    window_row: pd.Series,
) -> tuple[
    pd.DataFrame,
    pd.DataFrame,
    dict[str, object],
    dict[int, dict[date, np.ndarray]],
]:
    """Analyze current and proposed MODIS SG support for one event year."""
    year = int(EVENTS[site_id]["year"])
    grid = current_chip_grid(window_row, int(EVENTS[site_id]["utm_epsg"]))
    dates = date_sequence(date(year, 1, 1), date(year, 12, 31))
    inventory = load_fusion_inventory(site_id, year)
    reference_dates = set(inventory["reference_date_1"]) | set(
        inventory["reference_date_2"]
    )
    sg31, statuses = calculate_modis_sg31(
        site_id,
        set(dates) | reference_dates,
        grid,
    )
    arrays = {
        stage: np.zeros((len(dates), grid.height, grid.width), dtype=bool)
        for stage in MODIS_STAGES
    }
    daily_rows = []
    for index, day in enumerate(dates):
        masks = {
            "raw_mod21": np.isfinite(read_values(raw_modis_path(site_id, day), grid)),
            "sg17_min5": finite_mask(sg17_modis_path(site_id, day), grid),
            "sg31_min5": np.isfinite(
                sg31[MODIS_SG31_MIN_VALID_EXPLORATORY][day]
            ),
            "sg31_min11": np.isfinite(
                sg31[MODIS_SG31_MIN_VALID_PROPOSED][day]
            ),
        }
        for stage, mask in masks.items():
            arrays[stage][index] = mask
        daily_rows.append(
            {
                "site_id": site_id,
                "date": day.isoformat(),
                "sg31_status": statuses[day],
                **{
                    f"{stage}_valid_fraction": float(mask.mean())
                    for stage, mask in masks.items()
                },
            }
        )
    summary = pd.DataFrame(
        [
            summarize_boolean_stack(site_id, year, stage, stack, dates)
            for stage, stack in arrays.items()
        ]
    )
    plotting = {
        "site_id": site_id,
        "year": year,
        "dates": dates,
        "arrays": arrays,
        "grid": grid,
    }
    return pd.DataFrame(daily_rows), summary, plotting, sg31


def modis_holdout_site(site_id: str, window_row: pd.Series) -> pd.DataFrame:
    """Compare MODIS SG rules on weekly withheld observed centers."""
    year = int(EVENTS[site_id]["year"])
    grid = current_chip_grid(window_row, int(EVENTS[site_id]["utm_epsg"]))
    cache: dict[date, np.ndarray | None] = {}

    def raw(day: date) -> np.ndarray | None:
        if day not in cache:
            path = raw_modis_path(site_id, day)
            cache[day] = clean_lst(read_values(path, grid)) if path.exists() else None
        return cache[day]

    errors: dict[str, list[np.ndarray]] = defaultdict(list)
    estimated_counts: dict[str, int] = defaultdict(int)
    observed_total = 0
    tested_dates = 0
    center = date(year, 1, 1)
    while center <= date(year, 12, 31):
        days = [center + timedelta(days=offset) for offset in range(-15, 16)]
        selected = [raw(day) for day in days]
        if all(values is not None for values in selected):
            stack = np.stack(selected)
            truth = stack[15].copy()
            observed = np.isfinite(truth)
            if observed.any():
                stack[15, observed] = np.nan
                specifications = {
                    "sg17_min5": (stack[7:24], np.arange(-8, 9), 8, 5),
                    "sg31_min5": (stack, np.arange(-15, 16), 15, 5),
                    "sg31_min11": (stack, np.arange(-15, 16), 15, 11),
                }
                for method, (values, offsets, center_index, minimum) in specifications.items():
                    estimate, _ = sg_fill_center(
                        values,
                        offsets.astype(np.float64),
                        center_index,
                        minimum,
                        LST_RANGE,
                    )
                    valid = observed & np.isfinite(estimate)
                    estimated_counts[method] += int(valid.sum())
                    if valid.any():
                        errors[method].append(estimate[valid] - truth[valid])
                observed_total += int(observed.sum())
                tested_dates += 1
        center += timedelta(days=7)
    rows = []
    for method in ("sg17_min5", "sg31_min5", "sg31_min11"):
        error = np.concatenate(errors[method]) if errors[method] else np.asarray([])
        rows.append(
            {
                "site_id": site_id,
                "year": year,
                "method": method,
                "tested_center_dates": tested_dates,
                "withheld_observed_pixel_count": observed_total,
                "estimated_withheld_pixel_count": estimated_counts[method],
                "estimated_fraction": (
                    estimated_counts[method] / observed_total
                    if observed_total
                    else np.nan
                ),
                "mean_absolute_error_kelvin": (
                    float(np.mean(np.abs(error))) if error.size else np.nan
                ),
                "root_mean_square_error_kelvin": (
                    float(np.sqrt(np.mean(error**2))) if error.size else np.nan
                ),
                "mean_bias_kelvin": (
                    float(np.mean(error)) if error.size else np.nan
                ),
                "absolute_error_p95_kelvin": (
                    float(np.quantile(np.abs(error), 0.95))
                    if error.size
                    else np.nan
                ),
            }
        )
    return pd.DataFrame(rows)


def analyze_landsat_site(
    site_id: str,
    window_row: pd.Series,
) -> tuple[
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    dict[tuple[date, str], np.ndarray],
    dict[str, object],
]:
    """Compare acquisition-ordered SG5 with centred 91-day Landsat SG3M."""
    grid = current_chip_grid(window_row, int(EVENTS[site_id]["utm_epsg"]))
    records = discover_landsat_records(site_id)
    raw_values = {
        (record.day, record.scene_id): clean_lst(read_values(record.path, grid))
        for record in records
    }
    sg3m_values: dict[tuple[date, str], np.ndarray] = {}
    scene_rows = []
    window_indices: dict[int, list[int]] = {}
    for center_index, center in enumerate(records):
        selected_indices = [
            index
            for index, record in enumerate(records)
            if abs((record.day - center.day).days) <= LANDSAT_SG3M_HALF_DAYS
        ]
        window_indices[center_index] = selected_indices
        center_position = selected_indices.index(center_index)
        selected_records = [records[index] for index in selected_indices]
        stack = np.stack(
            [raw_values[(record.day, record.scene_id)] for record in selected_records]
        )
        offsets = np.asarray(
            [(record.day - center.day).days for record in selected_records],
            dtype=np.float64,
        )
        filled, _ = sg_fill_center(
            stack,
            offsets,
            center_position,
            LANDSAT_SG_MIN_VALID,
            LST_RANGE,
        )
        key = (center.day, center.scene_id)
        sg3m_values[key] = filled
        if center.day.year not in ANALYSIS_YEARS:
            continue
        raw_mask = np.isfinite(raw_values[key])
        sg5_mask = finite_mask(
            landsat_sg_path(site_id, center.day, center.scene_id),
            grid,
        )
        sg3m_mask = np.isfinite(filled)
        scene_rows.append(
            {
                "site_id": site_id,
                "date": center.day.isoformat(),
                "year": center.day.year,
                "era": era_for_year(center.day.year),
                "mission": center.mission,
                "scene_id": center.scene_id,
                "sg3m_window_scene_count": len(selected_indices),
                "sg3m_before_scene_count": center_position,
                "sg3m_after_scene_count": len(selected_indices) - center_position - 1,
                "raw_valid_fraction": float(raw_mask.mean()),
                "sg5_valid_fraction": float(sg5_mask.mean()),
                "sg3m_valid_fraction": float(sg3m_mask.mean()),
                "sg5_recovered_fraction_of_raw_missing": float(
                    np.count_nonzero(~raw_mask & sg5_mask)
                    / max(1, np.count_nonzero(~raw_mask))
                ),
                "sg3m_recovered_fraction_of_raw_missing": float(
                    np.count_nonzero(~raw_mask & sg3m_mask)
                    / max(1, np.count_nonzero(~raw_mask))
                ),
            }
        )

    holdout_errors: dict[tuple[str, str], list[np.ndarray]] = defaultdict(list)
    holdout_estimated: dict[tuple[str, str], int] = defaultdict(int)
    holdout_observed: dict[str, int] = defaultdict(int)
    holdout_centers: dict[str, int] = defaultdict(int)
    for center_index in range(LANDSAT_SG5_HALF_SCENES, len(records) - LANDSAT_SG5_HALF_SCENES):
        center = records[center_index]
        if center.day.year not in ANALYSIS_YEARS:
            continue
        era = era_for_year(center.day.year)
        key = (center.day, center.scene_id)
        truth = raw_values[key]
        observed = np.isfinite(truth)
        if not observed.any():
            continue
        sg5_indices = list(range(center_index - 2, center_index + 3))
        sg3m_indices = window_indices[center_index]
        specifications = {
            "SG5 acquisition-ordered": sg5_indices,
            "SG3M centred ±45 days": sg3m_indices,
        }
        for method, selected_indices in specifications.items():
            selected_records = [records[index] for index in selected_indices]
            stack = np.stack(
                [raw_values[(record.day, record.scene_id)] for record in selected_records]
            )
            center_position = selected_indices.index(center_index)
            stack[center_position, observed] = np.nan
            offsets = np.asarray(
                [(record.day - center.day).days for record in selected_records],
                dtype=np.float64,
            )
            estimate, _ = sg_fill_center(
                stack,
                offsets,
                center_position,
                LANDSAT_SG_MIN_VALID,
                LST_RANGE,
            )
            valid = observed & np.isfinite(estimate)
            holdout_estimated[(era, method)] += int(valid.sum())
            if valid.any():
                holdout_errors[(era, method)].append(estimate[valid] - truth[valid])
        holdout_observed[era] += int(observed.sum())
        holdout_centers[era] += 1

    holdout_rows = []
    for era in (era_for_year(2016), era_for_year(2022)):
        for method in ("SG5 acquisition-ordered", "SG3M centred ±45 days"):
            errors = holdout_errors[(era, method)]
            error = np.concatenate(errors) if errors else np.asarray([])
            estimated = holdout_estimated[(era, method)]
            observed = holdout_observed[era]
            holdout_rows.append(
                {
                    "site_id": site_id,
                    "era": era,
                    "method": method,
                    "tested_center_scenes": holdout_centers[era],
                    "withheld_observed_pixel_count": observed,
                    "estimated_withheld_pixel_count": estimated,
                    "estimated_fraction": estimated / observed if observed else np.nan,
                    "mean_absolute_error_kelvin": (
                        float(np.mean(np.abs(error))) if error.size else np.nan
                    ),
                    "root_mean_square_error_kelvin": (
                        float(np.sqrt(np.mean(error**2))) if error.size else np.nan
                    ),
                    "mean_bias_kelvin": (
                        float(np.mean(error)) if error.size else np.nan
                    ),
                    "absolute_error_p95_kelvin": (
                        float(np.quantile(np.abs(error), 0.95))
                        if error.size
                        else np.nan
                    ),
                }
            )

    scene_table = pd.DataFrame(scene_rows)
    annual_rows = []
    for year, selected in scene_table.groupby("year", sort=True):
        annual_rows.append(
            {
                "site_id": site_id,
                "year": int(year),
                "era": era_for_year(int(year)),
                "scene_count": len(selected),
                "landsat8_scene_count": int(
                    np.count_nonzero(selected["mission"] == "Landsat 8")
                ),
                "landsat9_scene_count": int(
                    np.count_nonzero(selected["mission"] == "Landsat 9")
                ),
                "median_sg3m_window_scene_count": float(
                    selected["sg3m_window_scene_count"].median()
                ),
                "mean_raw_valid_fraction": float(
                    selected["raw_valid_fraction"].mean()
                ),
                "mean_sg5_valid_fraction": float(
                    selected["sg5_valid_fraction"].mean()
                ),
                "mean_sg3m_valid_fraction": float(
                    selected["sg3m_valid_fraction"].mean()
                ),
                "sg3m_minus_sg5_percentage_points": float(
                    100
                    * (
                        selected["sg3m_valid_fraction"].mean()
                        - selected["sg5_valid_fraction"].mean()
                    )
                ),
            }
        )
    annual_table = pd.DataFrame(annual_rows)
    plotting = {
        "site_id": site_id,
        "scene_table": scene_table,
        "annual_table": annual_table,
    }
    return (
        scene_table,
        annual_table,
        pd.DataFrame(holdout_rows),
        {key: np.isfinite(value) for key, value in sg3m_values.items()},
        plotting,
    )


def analyze_fusion_site(
    site_id: str,
    window_row: pd.Series,
    sg31: dict[int, dict[date, np.ndarray]],
    landsat_sg3m_masks: dict[tuple[date, str], np.ndarray],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, object]]:
    """Calculate current and alternative attainable fusion-support masks."""
    year = int(EVENTS[site_id]["year"])
    grid = current_chip_grid(window_row, int(EVENTS[site_id]["utm_epsg"]))
    dates = date_sequence(date(year, 1, 1), date(year, 12, 31))
    inventory = load_fusion_inventory(site_id, year).set_index("date")
    modis17_cache: dict[date, np.ndarray] = {}
    landsat5_cache: dict[tuple[date, str], np.ndarray] = {}

    def modis17(day: date) -> np.ndarray:
        if day not in modis17_cache:
            modis17_cache[day] = finite_mask(sg17_modis_path(site_id, day), grid)
        return modis17_cache[day]

    def landsat5(day: date, scene: str) -> np.ndarray:
        key = (day, scene)
        if key not in landsat5_cache:
            landsat5_cache[key] = finite_mask(
                landsat_sg_path(site_id, day, scene),
                grid,
            )
        return landsat5_cache[key]

    arrays = {
        scenario: np.zeros((len(dates), grid.height, grid.width), dtype=bool)
        for scenario in FUSION_SCENARIOS
    }
    daily_rows = []
    validation = {
        "actual_valid": 0,
        "formula_valid": 0,
        "intersection": 0,
        "union": 0,
    }
    for index, day in enumerate(dates):
        actual = finite_mask(fused_path(site_id, day), grid)
        if day not in inventory.index:
            scenario_masks = {
                scenario: np.zeros_like(actual) for scenario in FUSION_SCENARIOS
            }
            scenario_masks["current"] = actual
            expected_current = np.zeros_like(actual)
        else:
            row = inventory.loc[day]
            ref1 = row["reference_date_1"]
            ref2 = row["reference_date_2"]
            scene1 = str(row["reference_scene_1"])
            scene2 = str(row["reference_scene_2"])
            fine5 = landsat5(ref1, scene1) & landsat5(ref2, scene2)
            fine3m = (
                landsat_sg3m_masks[(ref1, scene1)]
                & landsat_sg3m_masks[(ref2, scene2)]
            )
            coarse17_refs = modis17(ref1) & modis17(ref2)
            coarse31_5_refs = (
                np.isfinite(sg31[5][ref1]) & np.isfinite(sg31[5][ref2])
            )
            coarse31_11_refs = (
                np.isfinite(sg31[11][ref1]) & np.isfinite(sg31[11][ref2])
            )
            expected_current = modis17(day) & coarse17_refs & fine5
            scenario_masks = {
                "current": actual,
                "sg31_min5_sg5": (
                    np.isfinite(sg31[5][day]) & coarse31_5_refs & fine5
                ),
                "sg31_min5_sg3m": (
                    np.isfinite(sg31[5][day]) & coarse31_5_refs & fine3m
                ),
                "sg31_min11_sg5": (
                    np.isfinite(sg31[11][day]) & coarse31_11_refs & fine5
                ),
                "sg17_sg3m": modis17(day) & coarse17_refs & fine3m,
                "sg31_min11_sg3m": (
                    np.isfinite(sg31[11][day]) & coarse31_11_refs & fine3m
                ),
            }
        union = actual | expected_current
        validation["actual_valid"] += int(actual.sum())
        validation["formula_valid"] += int(expected_current.sum())
        validation["intersection"] += int((actual & expected_current).sum())
        validation["union"] += int(union.sum())
        for scenario, mask in scenario_masks.items():
            arrays[scenario][index] = mask
        daily_rows.append(
            {
                "site_id": site_id,
                "date": day.isoformat(),
                **{
                    f"{scenario}_valid_fraction": float(mask.mean())
                    for scenario, mask in scenario_masks.items()
                },
            }
        )
    summary = pd.DataFrame(
        [
            summarize_boolean_stack(site_id, year, scenario, stack, dates)
            for scenario, stack in arrays.items()
        ]
    )
    validation_table = pd.DataFrame(
        [
            {
                "site_id": site_id,
                "year": year,
                **validation,
                "formula_iou": (
                    validation["intersection"] / validation["union"]
                    if validation["union"]
                    else np.nan
                ),
            }
        ]
    )
    plotting = {
        "site_id": site_id,
        "year": year,
        "dates": dates,
        "arrays": arrays,
    }
    return pd.DataFrame(daily_rows), summary, validation_table, plotting


def plot_modis_daily(plotting_by_site: dict[str, dict[str, object]], path: Path, dpi: int) -> None:
    """Plot daily MODIS support under current and proposed rules."""
    figure, axes = plt.subplots(
        len(plotting_by_site),
        1,
        figsize=(11.5, 5.6),
        constrained_layout=True,
    )
    axes = np.atleast_1d(axes)
    for axis, (site_id, plotting) in zip(axes, plotting_by_site.items(), strict=True):
        for stage in MODIS_STAGES:
            daily = plotting["arrays"][stage].mean(axis=(1, 2))
            axis.plot(
                plotting["dates"],
                daily * 100,
                color=MODIS_COLOURS[stage],
                linewidth=0.9,
                alpha=0.82,
                label=MODIS_LABELS[stage],
            )
        axis.set_title(f"{site_id}, {plotting['year']}: current 5 × 5 km display chip")
        axis.set_ylabel("Valid area per day (%)")
        axis.set_ylim(-2, 102)
        axis.xaxis.set_major_locator(mdates.MonthLocator())
        axis.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
        axis.grid(color="#D9D9D9", linewidth=0.5)
    axes[0].legend(ncol=4, frameon=False, loc="upper center")
    figure.suptitle("MODIS LST continuity: effect of SG31 minimum-observation rule", fontsize=11)
    figure.savefig(path, dpi=dpi, bbox_inches="tight")
    figure.savefig(path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(figure)


def plot_landsat_transition(
    plotting_by_site: dict[str, dict[str, object]],
    holdout: pd.DataFrame,
    path: Path,
    dpi: int,
) -> None:
    """Plot acquisition availability, SG support, and holdout behavior."""
    figure, axes = plt.subplots(
        len(plotting_by_site),
        3,
        figsize=(13.5, 6.2),
        constrained_layout=True,
    )
    axes = np.atleast_2d(axes)
    for row, (site_id, plotting) in enumerate(plotting_by_site.items()):
        annual = plotting["annual_table"]
        years = annual["year"].to_numpy()
        axes[row, 0].bar(
            years,
            annual["landsat8_scene_count"],
            color=NEJM["red"],
            alpha=0.60,
            label="Landsat 8",
        )
        axes[row, 0].bar(
            years,
            annual["landsat9_scene_count"],
            bottom=annual["landsat8_scene_count"],
            color=NEJM["blue"],
            alpha=0.60,
            label="Landsat 9",
        )
        axes[row, 0].set_ylabel("Target-WRS acquisitions/year")
        axes[row, 0].set_title(f"{site_id}: scene availability")
        axes[row, 0].set_xticks(years)
        axes[row, 0].tick_params(axis="x", rotation=45)
        axes[row, 0].grid(axis="y", color="#D9D9D9", linewidth=0.5)
        if row == 0:
            axes[row, 0].legend(frameon=False, ncol=2)

        axes[row, 1].plot(
            years,
            annual["mean_raw_valid_fraction"] * 100,
            marker="o",
            color=NEJM["red"],
            label="Raw",
        )
        axes[row, 1].plot(
            years,
            annual["mean_sg5_valid_fraction"] * 100,
            marker="s",
            color=NEJM["blue"],
            label="SG5 current",
        )
        axes[row, 1].plot(
            years,
            annual["mean_sg3m_valid_fraction"] * 100,
            marker="^",
            color=NEJM["orange"],
            label="SG3M proposed",
        )
        axes[row, 1].set_ylabel("Mean valid area/scene (%)")
        axes[row, 1].set_title("Scene-level spatial support")
        axes[row, 1].set_xticks(years)
        axes[row, 1].tick_params(axis="x", rotation=45)
        axes[row, 1].grid(color="#D9D9D9", linewidth=0.5)
        if row == 0:
            axes[row, 1].legend(frameon=False, ncol=3)

        selected = holdout[holdout["site_id"] == site_id].copy()
        eras = [era_for_year(2016), era_for_year(2022)]
        methods = ["SG5 acquisition-ordered", "SG3M centred ±45 days"]
        x = np.arange(len(eras))
        width = 0.36
        for method_index, method in enumerate(methods):
            values = [
                float(
                    selected[
                        (selected["era"] == era) & (selected["method"] == method)
                    ]["estimated_fraction"].iloc[0]
                )
                for era in eras
            ]
            axes[row, 2].bar(
                x + (method_index - 0.5) * width,
                np.asarray(values) * 100,
                width,
                color=(NEJM["blue"], NEJM["orange"])[method_index],
                alpha=0.60,
                label=("SG5", "SG3M")[method_index],
            )
        axes[row, 2].set_xticks(x, ["2016–21\nL8", "2022–23\nL8+L9"])
        axes[row, 2].set_ylim(0, 105)
        axes[row, 2].set_ylabel("Withheld pixels estimated (%)")
        axes[row, 2].set_title("Observed-centre holdout")
        axes[row, 2].grid(axis="y", color="#D9D9D9", linewidth=0.5)
        if row == 0:
            axes[row, 2].legend(frameon=False, ncol=2)
    figure.suptitle(
        "Landsat SG3M pilot: calendar support before and after dual-mission availability",
        fontsize=11,
    )
    figure.savefig(path, dpi=dpi, bbox_inches="tight")
    figure.savefig(path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(figure)


def plot_fusion_summary(
    summaries: pd.DataFrame,
    path: Path,
    dpi: int,
) -> None:
    """Plot event-year fused support for current and alternative rules."""
    figure, axes = plt.subplots(
        2,
        1,
        figsize=(10.5, 6.8),
        constrained_layout=True,
    )
    colours = [
        NEJM["red"],
        NEJM["blue"],
        NEJM["orange"],
        NEJM["green"],
        NEJM["purple"],
        NEJM["slate"],
    ]
    x = np.arange(len(FUSION_SCENARIOS))
    width = 0.36
    for axis, site_id in zip(axes, sorted(summaries["site_id"].unique()), strict=True):
        selected = summaries.set_index(["site_id", "stage"])
        mean_values = np.asarray(
            [
                selected.loc[(site_id, scenario), "mean_pixel_day_valid_fraction"]
                for scenario in FUSION_SCENARIOS
            ]
        )
        minimum_values = np.asarray(
            [
                selected.loc[(site_id, scenario), "monthly_any_support_min"]
                for scenario in FUSION_SCENARIOS
            ]
        )
        axis.bar(
            x - width / 2,
            mean_values * 100,
            width,
            color=colours,
            alpha=0.60,
            label="Mean valid pixel-days",
        )
        axis.bar(
            x + width / 2,
            minimum_values * 100,
            width,
            color=colours,
            alpha=0.22,
            edgecolor=colours,
            linewidth=1,
            label="Worst monthly composite",
        )
        axis.set_xticks(x, [FUSION_LABELS[scenario] for scenario in FUSION_SCENARIOS])
        axis.set_ylim(0, 105)
        axis.set_ylabel("Spatial support (%)")
        year = int(EVENTS[site_id]["year"])
        axis.set_title(f"{site_id}, {year}: attainable fused-LST support")
        axis.grid(axis="y", color="#D9D9D9", linewidth=0.5)
    axes[0].legend(frameon=False, ncol=2, loc="upper left")
    figure.suptitle(
        "Fused-LST continuity sensitivity to MODIS and Landsat SG rules",
        fontsize=11,
    )
    figure.savefig(path, dpi=dpi, bbox_inches="tight")
    figure.savefig(path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(figure)


def plot_fusion_spatial_monthly(plotting: dict[str, object], path: Path, dpi: int) -> None:
    """Plot current and proposed monthly per-pixel valid-day fractions."""
    selected_scenarios = ("current", "sg31_min5_sg3m")
    cmap = LinearSegmentedColormap.from_list(
        "nejm_support",
        ["#F7F7F7", NEJM["yellow"], NEJM["blue"]],
    )
    months = np.asarray([day.month for day in plotting["dates"]])
    figure, axes = plt.subplots(
        2,
        12,
        figsize=(15.5, 3.7),
        sharex=True,
        sharey=True,
        constrained_layout=True,
    )
    image = None
    for row, scenario in enumerate(selected_scenarios):
        for month in range(1, 13):
            values = plotting["arrays"][scenario][months == month].mean(axis=0)
            axis = axes[row, month - 1]
            image = axis.imshow(values, vmin=0, vmax=1, cmap=cmap, interpolation="nearest")
            axis.set_xticks([])
            axis.set_yticks([])
            if row == 0:
                axis.set_title(date(2000, month, 1).strftime("%b"))
            if month == 1:
                axis.set_ylabel("Current" if row == 0 else "SG31(5) + SG3M")
            for spine in axis.spines.values():
                spine.set_color("#666666")
                spine.set_linewidth(0.35)
    if image is not None:
        colourbar = figure.colorbar(
            image,
            ax=axes,
            location="bottom",
            fraction=0.045,
            pad=0.06,
            aspect=60,
        )
        colourbar.set_label("Fraction of calendar days with attainable fused-LST support")
    figure.suptitle(
        f"{plotting['site_id']}, {plotting['year']}: current versus SG31(5) + SG3M",
        fontsize=11,
    )
    figure.savefig(path, dpi=dpi, bbox_inches="tight")
    figure.savefig(path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(figure)


def write_assumptions(output_dir: Path) -> None:
    """Write the pilot definitions in machine-readable form."""
    rows = [
        ("modis_current", "centred 17 calendar days (±8); minimum 5"),
        ("modis_proposed", "centred 31 calendar days (±15); minimum 11"),
        ("modis_comparator", "centred 31 calendar days (±15); minimum 5"),
        ("landsat_current", "five acquisition-ordered scenes; minimum 3"),
        ("landsat_proposed", "centred 91-day window (±45 days); minimum 3"),
        ("polynomial", "quadratic"),
        ("bracketing", "at least one finite observation before and after centre"),
        ("physical_range_kelvin", "250 to 350"),
        ("pre_period", "2016–2021 actual Landsat-8-dominated full years"),
        ("post_period", "2022–2023 actual Landsat-8+9 full years"),
        ("fusion_metric", "attainable five-input finite support; not predicted values"),
    ]
    pd.DataFrame(rows, columns=["parameter", "value"]).to_csv(
        output_dir / "pilot_assumptions.csv",
        index=False,
    )


def main() -> None:
    """Run all MODIS, Landsat, and combined fusion-support pilots."""
    args = parse_args()
    configure_plotting()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.figure_dir.mkdir(parents=True, exist_ok=True)
    write_assumptions(args.output_dir)
    windows = pd.read_csv(CURRENT_WINDOW_PATH).set_index("site_id")

    modis_daily_tables = []
    modis_summary_tables = []
    modis_holdout_tables = []
    landsat_scene_tables = []
    landsat_annual_tables = []
    landsat_holdout_tables = []
    fusion_daily_tables = []
    fusion_summary_tables = []
    fusion_validation_tables = []
    modis_plotting = {}
    landsat_plotting = {}
    fusion_plotting = {}

    for site_id in args.sites:
        print(f"Running MODIS SG31(11) pilot for {site_id}...", flush=True)
        modis_daily, modis_summary, modis_plot, sg31 = analyze_modis_site(
            site_id,
            windows.loc[site_id],
        )
        modis_daily_tables.append(modis_daily)
        modis_summary_tables.append(modis_summary)
        modis_holdout_tables.append(modis_holdout_site(site_id, windows.loc[site_id]))
        modis_plotting[site_id] = modis_plot

        print(f"Running Landsat SG3M pilot for {site_id}...", flush=True)
        scene, annual, holdout, sg3m_masks, landsat_plot = analyze_landsat_site(
            site_id,
            windows.loc[site_id],
        )
        landsat_scene_tables.append(scene)
        landsat_annual_tables.append(annual)
        landsat_holdout_tables.append(holdout)
        landsat_plotting[site_id] = landsat_plot

        print(f"Combining fusion support for {site_id}...", flush=True)
        fusion_daily, fusion_summary, validation, fusion_plot = analyze_fusion_site(
            site_id,
            windows.loc[site_id],
            sg31,
            sg3m_masks,
        )
        fusion_daily_tables.append(fusion_daily)
        fusion_summary_tables.append(fusion_summary)
        fusion_validation_tables.append(validation)
        fusion_plotting[site_id] = fusion_plot
        plot_fusion_spatial_monthly(
            fusion_plot,
            args.figure_dir
            / f"fusion_sg31_min5_sg3m_spatial_{site_id}_{fusion_plot['year']}.png",
            args.dpi,
        )

    modis_daily = pd.concat(modis_daily_tables, ignore_index=True)
    modis_summary = pd.concat(modis_summary_tables, ignore_index=True)
    modis_holdout = pd.concat(modis_holdout_tables, ignore_index=True)
    landsat_scene = pd.concat(landsat_scene_tables, ignore_index=True)
    landsat_annual = pd.concat(landsat_annual_tables, ignore_index=True)
    landsat_holdout = pd.concat(landsat_holdout_tables, ignore_index=True)
    fusion_daily = pd.concat(fusion_daily_tables, ignore_index=True)
    fusion_summary = pd.concat(fusion_summary_tables, ignore_index=True)
    fusion_validation = pd.concat(fusion_validation_tables, ignore_index=True)

    output_tables = {
        "modis_daily_continuity.csv": modis_daily,
        "modis_stage_summary.csv": modis_summary,
        "modis_withheld_observation_validation.csv": modis_holdout,
        "landsat_scene_support.csv": landsat_scene,
        "landsat_annual_summary.csv": landsat_annual,
        "landsat_withheld_observation_validation.csv": landsat_holdout,
        "fusion_daily_support.csv": fusion_daily,
        "fusion_scenario_summary.csv": fusion_summary,
        "fusion_support_formula_validation.csv": fusion_validation,
    }
    for filename, table in output_tables.items():
        table.to_csv(args.output_dir / filename, index=False)

    plot_modis_daily(
        modis_plotting,
        args.figure_dir / "modis_sg31_min11_daily_continuity.png",
        args.dpi,
    )
    plot_landsat_transition(
        landsat_plotting,
        landsat_holdout,
        args.figure_dir / "landsat_sg3m_pre_post_landsat9.png",
        args.dpi,
    )
    plot_fusion_summary(
        fusion_summary,
        args.figure_dir / "fusion_sg31_sg3m_summary.png",
        args.dpi,
    )
    print(f"Outputs written to {args.output_dir}", flush=True)


if __name__ == "__main__":
    main()
