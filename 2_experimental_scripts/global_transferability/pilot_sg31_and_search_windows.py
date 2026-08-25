#!/usr/bin/env python3
"""
Script: pilot_sg31_and_search_windows.py
Objective: Test a 31-day MODIS LST SG window and find continuous cropland dSMADI display windows for CH-Oe2 and US-Mo3.
Author: Yi Yu, OpenAI Codex
Created: 2026-08-23
Last updated: 2026-08-25
Inputs: Daily MOD21A1D LST, SG/fused LST, fusion inventories, dSMADI, WorldCover, and current display-window metadata.
Outputs: SG31 continuity tables, fusion-support validation, adaptive window-search tables, and spatial/time-series figures.
Usage: python /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/pilot_sg31_and_search_windows.py
Dependencies: numpy, pandas, numba, matplotlib, rasterio, pyproj
"""

from __future__ import annotations

import argparse
import calendar
from dataclasses import dataclass
from datetime import date, timedelta
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
from pyproj import Transformer
import rasterio
from affine import Affine
from rasterio.enums import Resampling
from rasterio.vrt import WarpedVRT


PROJECT_ROOT = Path("/g/data/ym05/agri_drought")
SCRATCH_ROOT = Path("/scratch/os22/yy4778/agri_drought/global")
CODE_ROOT = Path(
    "/g/data/ym05/github/yuyi13/dSMADI/"
    "2_experimental_scripts/global_transferability"
)
if str(CODE_ROOT) not in sys.path:
    sys.path.insert(0, str(CODE_ROOT))

from fusion_common import sg_fill_center  # noqa: E402


CURRENT_WINDOW_PATH = (
    PROJECT_ROOT
    / "global_transferability"
    / "evaluation"
    / "modis"
    / "drought_story_spatial_windows.csv"
)
DEFAULT_OUTPUT_DIR = (
    PROJECT_ROOT
    / "global_transferability"
    / "evaluation"
    / "modis"
    / "sg31_window_pilot"
)
DEFAULT_FIGURE_DIR = PROJECT_ROOT / "figures" / "global_transferability"
FUSION_INVENTORY_ROOT = SCRATCH_ROOT / "inventory" / "fusion"

CHIP_SIZE_M = 5000
RESOLUTION_M = 100
CHIP_CELLS = CHIP_SIZE_M // RESOLUTION_M
SG17_HALF_WINDOW = 8
SG31_HALF_WINDOW = 15
SG_MIN_VALID = 5
LST_RANGE = (250.0, 350.0)
CROP_CLASS = 40
CROP_THRESHOLD = 0.60
GOOD_MONTHLY_SUPPORT = 0.90
SEARCH_RADII_KM = (10, 20, 30, 40, 50)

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

EVENTS = {
    "CH-Oe2": {"year": 2022, "utm_epsg": 32632},
    "US-Mo3": {"year": 2023, "utm_epsg": 32615},
}

STAGES = (
    "raw_mod21",
    "sg17_mod21",
    "sg31_mod21",
    "fused_current",
    "fused_sg31_support",
)
STAGE_LABELS = {
    "raw_mod21": "Raw MOD21",
    "sg17_mod21": "SG17 MOD21 (current)",
    "sg31_mod21": "SG31 MOD21 (pilot)",
    "fused_current": "Fused LST (current)",
    "fused_sg31_support": "Fused LST (SG31 support)",
}
STAGE_COLOURS = {
    "raw_mod21": NEJM["red"],
    "sg17_mod21": NEJM["blue"],
    "sg31_mod21": NEJM["orange"],
    "fused_current": NEJM["green"],
    "fused_sg31_support": NEJM["purple"],
}


@dataclass(frozen=True)
class RasterGrid:
    """A target grid for deterministic raster reprojection."""

    crs: str
    transform: Affine
    width: int
    height: int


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
    parser.add_argument("--skip-sg31", action="store_true")
    parser.add_argument("--skip-window-search", action="store_true")
    return parser.parse_args()


def configure_plotting() -> None:
    """Apply the project plotting standard."""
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


def date_sequence(start: date, end: date) -> list[date]:
    """Return an inclusive daily date sequence."""
    return [
        start + timedelta(days=offset)
        for offset in range((end - start).days + 1)
    ]


def current_chip_grid(window: pd.Series, epsg: int) -> RasterGrid:
    """Build the exact current 5 km by 5 km display grid."""
    half = CHIP_SIZE_M / 2
    transform = Affine(
        RESOLUTION_M,
        0.0,
        float(window["centre_easting_m"]) - half,
        0.0,
        -RESOLUTION_M,
        float(window["centre_northing_m"]) + half,
    )
    return RasterGrid(
        crs=f"EPSG:{epsg}",
        transform=transform,
        width=CHIP_CELLS,
        height=CHIP_CELLS,
    )


def search_grid(
    tower_easting: float,
    tower_northing: float,
    epsg: int,
    maximum_radius_km: int,
) -> RasterGrid:
    """Build a grid covering all candidate centers and their 5 km chips."""
    half_extent = maximum_radius_km * 1000 + CHIP_SIZE_M / 2
    cells = int(round(2 * half_extent / RESOLUTION_M))
    return RasterGrid(
        crs=f"EPSG:{epsg}",
        transform=Affine(
            RESOLUTION_M,
            0.0,
            tower_easting - half_extent,
            0.0,
            -RESOLUTION_M,
            tower_northing + half_extent,
        ),
        width=cells,
        height=cells,
    )


def read_values(
    path: Path,
    grid: RasterGrid,
    *,
    band: int = 1,
    resampling: Resampling = Resampling.nearest,
) -> np.ndarray:
    """Read one raster band on a fixed grid, representing nodata as NaN."""
    if not path.exists():
        return np.full((grid.height, grid.width), np.nan, dtype=np.float32)
    with rasterio.open(path) as source:
        with WarpedVRT(
            source,
            crs=grid.crs,
            transform=grid.transform,
            width=grid.width,
            height=grid.height,
            resampling=resampling,
            dtype="float32",
            src_nodata=source.nodata,
            nodata=np.nan,
        ) as vrt:
            return vrt.read(band, masked=True).filled(np.nan).astype(
                np.float32,
                copy=False,
            )


def finite_mask(path: Path, grid: RasterGrid) -> np.ndarray:
    """Return the finite-pixel mask of a raster on the selected grid."""
    return np.isfinite(read_values(path, grid))


def raw_modis_path(site_id: str, day: date) -> Path:
    """Return the raw daily GEE MOD21A1D export path."""
    return (
        SCRATCH_ROOT
        / "raw"
        / "gee"
        / "modis_lst"
        / site_id
        / f"{day:%Y}"
        / f"modis_lst_{site_id}_{day:%Y%m%d}_0p001.tif"
    )


def sg17_modis_path(site_id: str, day: date) -> Path:
    """Return the current 17-calendar-day SG MODIS LST path."""
    return (
        SCRATCH_ROOT
        / "prepared"
        / "fusion_inputs"
        / "moderate"
        / "modis_lst"
        / site_id
        / f"{day:%Y}"
        / f"modis_lst_{site_id}_{day:%Y%m%d}_sg_0p001.tif"
    )


def fused_path(site_id: str, day: date) -> Path:
    """Return the current high-resolution gap-filled fusion path."""
    return (
        SCRATCH_ROOT
        / "fused_gapfilled"
        / "lst"
        / site_id
        / f"{day:%Y}"
        / f"fused_gapfilled_lst_{site_id}_{day:%Y%m%d}_0p001.tif"
    )


def dsmadi_path(site_id: str, day: date) -> Path:
    """Return the current high-resolution dSMADI path."""
    return (
        SCRATCH_ROOT
        / "indices"
        / "highres"
        / "gapfilled"
        / "modis"
        / site_id
        / "smadi_log"
        / f"{day:%Y}"
        / f"smadi_log_highres_{site_id}_{day:%Y%m%d}.tif"
    )


def worldcover_path(site_id: str) -> Path:
    """Return the site WorldCover raster path."""
    return (
        PROJECT_ROOT
        / "global_transferability"
        / "reference"
        / "esa_worldcover_2021"
        / f"worldcover_v200_2021_{site_id}_0p001.tif"
    )


def landsat_sg_path(site_id: str, day: date, scene_id: str) -> Path:
    """Return one SG-filtered Landsat LST fusion-reference path."""
    return (
        SCRATCH_ROOT
        / "prepared"
        / "fusion_inputs"
        / "landsat"
        / "lst"
        / site_id
        / f"{day:%Y}"
        / f"lst_{site_id}_{day.isoformat()}_{scene_id}_sg_0p001.tif"
    )


def load_fusion_inventory(site_id: str, year: int) -> pd.DataFrame:
    """Load and subset the production fusion inventory to one event year."""
    path = (
        FUSION_INVENTORY_ROOT
        / f"fusion_lst_none_{site_id}_20150801_20240331.csv"
    )
    inventory = pd.read_csv(path)
    inventory["date"] = pd.to_datetime(inventory["date"]).dt.date
    for column in ("reference_date_1", "reference_date_2"):
        inventory[column] = pd.to_datetime(inventory[column]).dt.date
    return inventory[
        inventory["date"].map(lambda value: value.year == year)
    ].copy()


def calculate_sg31_centers(
    site_id: str,
    centers: set[date],
    grid: RasterGrid,
) -> tuple[dict[date, np.ndarray], dict[date, str]]:
    """Apply the production SG algorithm with a centered 31-day window."""
    raw_cache: dict[date, np.ndarray | None] = {}

    def load_raw(day: date) -> np.ndarray | None:
        if day not in raw_cache:
            path = raw_modis_path(site_id, day)
            if not path.exists():
                raw_cache[day] = None
            else:
                values = read_values(path, grid, band=1)
                values[
                    np.isfinite(values)
                    & ((values < LST_RANGE[0]) | (values > LST_RANGE[1]))
                ] = np.nan
                raw_cache[day] = values
        return raw_cache[day]

    results: dict[date, np.ndarray] = {}
    statuses: dict[date, str] = {}
    offsets = np.arange(
        -SG31_HALF_WINDOW,
        SG31_HALF_WINDOW + 1,
        dtype=np.float64,
    )
    for center in sorted(centers):
        center_values = load_raw(center)
        if center_values is None:
            results[center] = np.full(
                (grid.height, grid.width),
                np.nan,
                dtype=np.float64,
            )
            statuses[center] = "missing_center_file"
            continue
        days = [
            center + timedelta(days=offset)
            for offset in range(-SG31_HALF_WINDOW, SG31_HALF_WINDOW + 1)
        ]
        selected = [load_raw(day) for day in days]
        if any(values is None for values in selected):
            results[center] = center_values.astype(np.float64, copy=True)
            statuses[center] = "incomplete_window_copied"
            continue
        stack = np.stack(selected).astype(np.float64, copy=False)
        filled, _ = sg_fill_center(
            stack,
            offsets,
            SG31_HALF_WINDOW,
            SG_MIN_VALID,
            LST_RANGE,
        )
        results[center] = filled
        statuses[center] = "fillable"
    return results, statuses


def longest_run(condition: np.ndarray) -> int:
    """Return the longest consecutive run of True values."""
    maximum = 0
    current = 0
    for value in condition:
        if value:
            current += 1
            maximum = max(maximum, current)
        else:
            current = 0
    return maximum


def monthly_stage_maps(
    dates: list[date],
    arrays: dict[str, np.ndarray],
) -> dict[str, dict[int, np.ndarray]]:
    """Calculate per-pixel monthly valid-day fractions for all stages."""
    date_months = np.asarray([day.month for day in dates])
    return {
        stage: {
            month: stack[date_months == month].mean(axis=0)
            for month in range(1, 13)
        }
        for stage, stack in arrays.items()
    }


def summarize_sg_stages(
    site_id: str,
    year: int,
    dates: list[date],
    arrays: dict[str, np.ndarray],
) -> pd.DataFrame:
    """Summarize annual continuity for each MODIS/fusion stage."""
    rows = []
    date_months = np.asarray([day.month for day in dates])
    for stage, stack in arrays.items():
        daily = stack.mean(axis=(1, 2))
        monthly_any = []
        monthly_mean = []
        for month in range(1, 13):
            selected = stack[date_months == month]
            monthly_any.append(float(selected.any(axis=0).mean()))
            monthly_mean.append(float(selected.mean(axis=0).mean()))
        rows.append(
            {
                "site_id": site_id,
                "year": year,
                "stage": stage,
                "stage_label": STAGE_LABELS[stage],
                "mean_pixel_day_valid_fraction": float(stack.mean()),
                "daily_coverage_p05": float(np.quantile(daily, 0.05)),
                "daily_coverage_median": float(np.median(daily)),
                "days_with_zero_support": int(np.count_nonzero(daily == 0)),
                "days_below_10pct_support": int(
                    np.count_nonzero(daily < 0.10)
                ),
                "longest_run_below_10pct_days": longest_run(daily < 0.10),
                "monthly_any_support_mean": float(np.mean(monthly_any)),
                "monthly_any_support_min": float(np.min(monthly_any)),
                "monthly_mean_valid_day_fraction_min": float(
                    np.min(monthly_mean)
                ),
            }
        )
    return pd.DataFrame(rows)


def analyze_sg31_site(
    site_id: str,
    current_window: pd.Series,
) -> tuple[
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    dict[str, object],
]:
    """Run the SG31 and fused-support pilot for one site-event year."""
    year = int(EVENTS[site_id]["year"])
    grid = current_chip_grid(current_window, int(EVENTS[site_id]["utm_epsg"]))
    dates = date_sequence(date(year, 1, 1), date(year, 12, 31))
    inventory = load_fusion_inventory(site_id, year)
    inventory_by_date = inventory.set_index("date")
    reference_dates = set(inventory["reference_date_1"]) | set(
        inventory["reference_date_2"]
    )
    sg31, sg31_status = calculate_sg31_centers(
        site_id,
        set(dates) | reference_dates,
        grid,
    )

    arrays = {
        stage: np.zeros((len(dates), grid.height, grid.width), dtype=bool)
        for stage in STAGES
    }
    daily_rows: list[dict[str, object]] = []
    validation_rows: list[dict[str, object]] = []
    fine_mask_cache: dict[tuple[date, str], np.ndarray] = {}
    sg17_mask_cache: dict[date, np.ndarray] = {}

    def sg17_mask(day: date) -> np.ndarray:
        if day not in sg17_mask_cache:
            sg17_mask_cache[day] = finite_mask(
                sg17_modis_path(site_id, day),
                grid,
            )
        return sg17_mask_cache[day]

    def fine_mask(day: date, scene: str) -> np.ndarray:
        key = (day, scene)
        if key not in fine_mask_cache:
            fine_mask_cache[key] = finite_mask(
                landsat_sg_path(site_id, day, scene),
                grid,
            )
        return fine_mask_cache[key]

    for index, day in enumerate(dates):
        raw = np.isfinite(read_values(raw_modis_path(site_id, day), grid))
        current_sg = sg17_mask(day)
        pilot_sg = np.isfinite(sg31[day])
        current_fused = finite_mask(fused_path(site_id, day), grid)
        if day in inventory_by_date.index:
            row = inventory_by_date.loc[day]
            reference_1 = row["reference_date_1"]
            reference_2 = row["reference_date_2"]
            scene_1 = str(row["reference_scene_1"])
            scene_2 = str(row["reference_scene_2"])
            reference_fine = fine_mask(reference_1, scene_1) & fine_mask(
                reference_2,
                scene_2,
            )
            expected_current = (
                current_sg
                & sg17_mask(reference_1)
                & sg17_mask(reference_2)
                & reference_fine
            )
            pilot_fused_support = (
                pilot_sg
                & np.isfinite(sg31[reference_1])
                & np.isfinite(sg31[reference_2])
                & reference_fine
            )
            reference_1_text = reference_1.isoformat()
            reference_2_text = reference_2.isoformat()
        else:
            # Production has no fusion-inventory row when the target MOD21
            # centre file is absent, so neither SG window can create a target.
            expected_current = np.zeros_like(current_sg)
            pilot_fused_support = np.zeros_like(pilot_sg)
            reference_1_text = ""
            reference_2_text = ""
        masks = {
            "raw_mod21": raw,
            "sg17_mod21": current_sg,
            "sg31_mod21": pilot_sg,
            "fused_current": current_fused,
            "fused_sg31_support": pilot_fused_support,
        }
        for stage, mask in masks.items():
            arrays[stage][index] = mask
        union = current_fused | expected_current
        validation_rows.append(
            {
                "site_id": site_id,
                "date": day.isoformat(),
                "actual_fused_valid_pixels": int(current_fused.sum()),
                "formula_valid_pixels": int(expected_current.sum()),
                "intersection_valid_pixels": int(
                    np.count_nonzero(current_fused & expected_current)
                ),
                "union_valid_pixels": int(union.sum()),
                "actual_outside_formula_pixels": int(
                    np.count_nonzero(current_fused & ~expected_current)
                ),
                "formula_outside_actual_pixels": int(
                    np.count_nonzero(expected_current & ~current_fused)
                ),
            }
        )
        daily_rows.append(
            {
                "site_id": site_id,
                "date": day.isoformat(),
                "month": f"{year}-{day.month:02d}",
                "sg31_status": sg31_status[day],
                "reference_date_1": reference_1_text,
                "reference_date_2": reference_2_text,
                **{
                    f"{stage}_valid_fraction": float(mask.mean())
                    for stage, mask in masks.items()
                },
            }
        )

    monthly_rows = []
    date_months = np.asarray([day.month for day in dates])
    for month in range(1, 13):
        selected = date_months == month
        for stage, stack in arrays.items():
            month_stack = stack[selected]
            monthly_rows.append(
                {
                    "site_id": site_id,
                    "month": f"{year}-{month:02d}",
                    "stage": stage,
                    "stage_label": STAGE_LABELS[stage],
                    "mean_valid_day_fraction": float(month_stack.mean()),
                    "any_valid_day_fraction": float(
                        month_stack.any(axis=0).mean()
                    ),
                    "all_days_valid_fraction": float(
                        month_stack.all(axis=0).mean()
                    ),
                }
            )

    validation = pd.DataFrame(validation_rows)
    actual_total = int(validation["actual_fused_valid_pixels"].sum())
    formula_total = int(validation["formula_valid_pixels"].sum())
    intersection_total = int(validation["intersection_valid_pixels"].sum())
    union_total = int(validation["union_valid_pixels"].sum())
    validation_summary = pd.DataFrame(
        [
            {
                "site_id": site_id,
                "year": year,
                "actual_fused_valid_pixel_days": actual_total,
                "formula_valid_pixel_days": formula_total,
                "intersection_valid_pixel_days": intersection_total,
                "union_valid_pixel_days": union_total,
                "formula_precision_against_actual": (
                    intersection_total / formula_total if formula_total else np.nan
                ),
                "formula_recall_against_actual": (
                    intersection_total / actual_total if actual_total else np.nan
                ),
                "formula_iou_against_actual": (
                    intersection_total / union_total if union_total else np.nan
                ),
                "actual_outside_formula_pixel_days": int(
                    validation["actual_outside_formula_pixels"].sum()
                ),
                "formula_outside_actual_pixel_days": int(
                    validation["formula_outside_actual_pixels"].sum()
                ),
            }
        ]
    )
    plotting = {
        "site_id": site_id,
        "year": year,
        "dates": dates,
        "arrays": arrays,
        "monthly_maps": monthly_stage_maps(dates, arrays),
    }
    return (
        pd.DataFrame(daily_rows),
        pd.DataFrame(monthly_rows),
        summarize_sg_stages(site_id, year, dates, arrays),
        validation_summary,
        plotting,
    )


def validate_sg_holdout_site(
    site_id: str,
    current_window: pd.Series,
) -> pd.DataFrame:
    """Withhold observed weekly centers and compare SG17/SG31 estimates."""
    year = int(EVENTS[site_id]["year"])
    grid = current_chip_grid(current_window, int(EVENTS[site_id]["utm_epsg"]))
    raw_cache: dict[date, np.ndarray | None] = {}

    def load_raw(day: date) -> np.ndarray | None:
        if day not in raw_cache:
            path = raw_modis_path(site_id, day)
            if not path.exists():
                raw_cache[day] = None
            else:
                values = read_values(path, grid).astype(np.float64)
                values[
                    np.isfinite(values)
                    & ((values < LST_RANGE[0]) | (values > LST_RANGE[1]))
                ] = np.nan
                raw_cache[day] = values
        return raw_cache[day]

    errors: dict[int, list[np.ndarray]] = {17: [], 31: []}
    observed_total = 0
    tested_centers = 0
    center = date(year, 1, 1)
    while center <= date(year, 12, 31):
        days = [
            center + timedelta(days=offset)
            for offset in range(-SG31_HALF_WINDOW, SG31_HALF_WINDOW + 1)
        ]
        selected = [load_raw(day) for day in days]
        if all(values is not None for values in selected):
            stack = np.stack(selected)
            truth = stack[SG31_HALF_WINDOW].copy()
            observed = np.isfinite(truth)
            if observed.any():
                stack[SG31_HALF_WINDOW, observed] = np.nan
                estimate_31, _ = sg_fill_center(
                    stack,
                    np.arange(-15, 16, dtype=np.float64),
                    SG31_HALF_WINDOW,
                    SG_MIN_VALID,
                    LST_RANGE,
                )
                estimate_17, _ = sg_fill_center(
                    stack[7:24],
                    np.arange(-8, 9, dtype=np.float64),
                    SG17_HALF_WINDOW,
                    SG_MIN_VALID,
                    LST_RANGE,
                )
                for window, estimate in ((17, estimate_17), (31, estimate_31)):
                    valid = observed & np.isfinite(estimate)
                    if valid.any():
                        errors[window].append(estimate[valid] - truth[valid])
                observed_total += int(observed.sum())
                tested_centers += 1
        center += timedelta(days=7)

    rows = []
    for window in (17, 31):
        error = (
            np.concatenate(errors[window])
            if errors[window]
            else np.asarray([], dtype=np.float64)
        )
        rows.append(
            {
                "site_id": site_id,
                "year": year,
                "sg_calendar_window_days": window,
                "sampling_interval_days": 7,
                "tested_center_dates": tested_centers,
                "withheld_observed_pixel_count": observed_total,
                "estimated_withheld_pixel_count": len(error),
                "estimated_fraction": (
                    len(error) / observed_total if observed_total else np.nan
                ),
                "mean_absolute_error_kelvin": (
                    float(np.mean(np.abs(error))) if len(error) else np.nan
                ),
                "root_mean_square_error_kelvin": (
                    float(np.sqrt(np.mean(error**2))) if len(error) else np.nan
                ),
                "mean_bias_kelvin": (
                    float(np.mean(error)) if len(error) else np.nan
                ),
                "absolute_error_p95_kelvin": (
                    float(np.quantile(np.abs(error), 0.95))
                    if len(error)
                    else np.nan
                ),
            }
        )
    return pd.DataFrame(rows)


def plot_sg31_daily(
    plotting_by_site: dict[str, dict[str, object]],
    output_path: Path,
    dpi: int,
) -> None:
    """Plot daily coverage through the current and SG31 support chains."""
    figure, axes = plt.subplots(
        len(plotting_by_site),
        1,
        figsize=(11.5, 5.6),
        sharex=False,
        constrained_layout=True,
    )
    axes = np.atleast_1d(axes)
    for axis, (site_id, plotting) in zip(
        axes,
        plotting_by_site.items(),
        strict=True,
    ):
        dates = plotting["dates"]
        arrays = plotting["arrays"]
        for stage in STAGES:
            daily = arrays[stage].mean(axis=(1, 2))
            axis.plot(
                dates,
                daily * 100,
                color=STAGE_COLOURS[stage],
                linewidth=0.9,
                alpha=0.82,
                label=STAGE_LABELS[stage],
            )
        axis.set_title(f"{site_id}, {plotting['year']}: exact current 5 × 5 km chip")
        axis.set_ylabel("Valid area per day (%)")
        axis.set_ylim(-2, 102)
        axis.grid(color="#D9D9D9", linewidth=0.5, alpha=0.8)
        axis.xaxis.set_major_locator(mdates.MonthLocator())
        axis.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
    axes[0].legend(ncol=5, loc="upper center", frameon=False)
    figure.suptitle(
        "Continuity pilot: current 17-day SG versus centered 31-calendar-day SG",
        fontsize=11,
    )
    figure.savefig(output_path, dpi=dpi, bbox_inches="tight")
    figure.savefig(output_path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(figure)


def plot_sg31_spatial_monthly(
    plotting: dict[str, object],
    output_path: Path,
    dpi: int,
) -> None:
    """Plot 12-month spatial valid-day fractions for current and SG31 masks."""
    selected_stages = (
        "sg17_mod21",
        "sg31_mod21",
        "fused_current",
        "fused_sg31_support",
    )
    cmap = LinearSegmentedColormap.from_list(
        "nejm_support",
        ["#F7F7F7", NEJM["yellow"], NEJM["blue"]],
    )
    figure, axes = plt.subplots(
        len(selected_stages),
        12,
        figsize=(15.5, 6.2),
        sharex=True,
        sharey=True,
        constrained_layout=True,
    )
    image = None
    for row, stage in enumerate(selected_stages):
        for month in range(1, 13):
            axis = axes[row, month - 1]
            image = axis.imshow(
                plotting["monthly_maps"][stage][month],
                vmin=0,
                vmax=1,
                cmap=cmap,
                origin="upper",
                extent=(0, 5, 0, 5),
                interpolation="nearest",
            )
            axis.set_xticks([])
            axis.set_yticks([])
            if row == 0:
                axis.set_title(calendar.month_abbr[month])
            if month == 1:
                axis.set_ylabel(STAGE_LABELS[stage])
            for spine in axis.spines.values():
                spine.set_linewidth(0.35)
                spine.set_color("#666666")
    if image is not None:
        colourbar = figure.colorbar(
            image,
            ax=axes,
            location="bottom",
            fraction=0.025,
            pad=0.035,
            aspect=60,
        )
        colourbar.set_label("Fraction of calendar days valid in each pixel")
    figure.suptitle(
        f"{plotting['site_id']}, {plotting['year']}: monthly spatial continuity in the current display chip",
        fontsize=11,
    )
    figure.savefig(output_path, dpi=dpi, bbox_inches="tight")
    figure.savefig(output_path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(figure)


def integral_image(values: np.ndarray) -> np.ndarray:
    """Return a zero-padded summed-area table."""
    return np.pad(
        values.astype(np.float64).cumsum(axis=0).cumsum(axis=1),
        ((1, 0), (1, 0)),
    )


def window_sums(
    values: np.ndarray,
    row_starts: np.ndarray,
    column_starts: np.ndarray,
    size: int = CHIP_CELLS,
) -> np.ndarray:
    """Calculate rectangular sums for parallel same-size windows."""
    table = integral_image(values)
    row_ends = row_starts + size
    column_ends = column_starts + size
    return (
        table[row_ends, column_ends]
        - table[row_starts, column_ends]
        - table[row_ends, column_starts]
        + table[row_starts, column_starts]
    )


def candidate_table(
    radius_km: int,
    monthly_counts: np.ndarray,
    monthly_days: np.ndarray,
    crop_mask: np.ndarray,
    tower_easting: float,
    tower_northing: float,
    grid: RasterGrid,
) -> pd.DataFrame:
    """Score all 5 km windows with centers inside one search radius."""
    radius_m = radius_km * 1000
    offsets = np.arange(-radius_m, radius_m + 1, RESOLUTION_M)
    delta_easting, delta_northing = np.meshgrid(offsets, offsets)
    delta_easting = delta_easting.ravel().astype(int)
    delta_northing = delta_northing.ravel().astype(int)
    maximum_radius_m = (grid.width * RESOLUTION_M - CHIP_SIZE_M) / 2
    column_starts = (
        (maximum_radius_m + delta_easting) / RESOLUTION_M
    ).round().astype(int)
    row_starts = (
        (maximum_radius_m - delta_northing) / RESOLUTION_M
    ).round().astype(int)
    pixel_count = CHIP_CELLS * CHIP_CELLS
    month_support = np.column_stack(
        [
            window_sums(monthly_counts[month] > 0, row_starts, column_starts)
            / pixel_count
            for month in range(12)
        ]
    )
    month_daily = np.column_stack(
        [
            window_sums(monthly_counts[month], row_starts, column_starts)
            / (float(pixel_count) * float(monthly_days[month]))
            for month in range(12)
        ]
    )
    crop_fraction = (
        window_sums(crop_mask, row_starts, column_starts) / pixel_count
    )
    table = pd.DataFrame(
        {
            "offset_easting_m": delta_easting,
            "offset_northing_m": delta_northing,
            "distance_from_tower_m": np.hypot(
                delta_easting,
                delta_northing,
            ),
            "centre_easting_m": tower_easting + delta_easting,
            "centre_northing_m": tower_northing + delta_northing,
            "cropland_fraction": crop_fraction,
            "monthly_min_any_support": month_support.min(axis=1),
            "monthly_q25_any_support": np.quantile(
                month_support,
                0.25,
                axis=1,
            ),
            "monthly_mean_any_support": month_support.mean(axis=1),
            "annual_mean_daily_support": (
                month_daily * monthly_days[np.newaxis, :]
            ).sum(axis=1)
            / monthly_days.sum(),
            "months_at_least_90pct": (month_support >= 0.90).sum(axis=1),
            "months_with_no_support": (month_support == 0).sum(axis=1),
            "row_start": row_starts,
            "column_start": column_starts,
            "search_radius_km": radius_km,
        }
    )
    for month in range(1, 13):
        table[f"month_{month:02d}_any_support"] = month_support[:, month - 1]
        table[f"month_{month:02d}_mean_daily_support"] = month_daily[
            :,
            month - 1,
        ]
    table["good_continuity"] = (
        table["monthly_min_any_support"] >= GOOD_MONTHLY_SUPPORT
    )
    table["good_continuity_and_crop"] = (
        table["good_continuity"]
        & (table["cropland_fraction"] >= CROP_THRESHOLD)
    )
    return table


def rank_candidates(
    candidates: pd.DataFrame,
    mode: str,
) -> pd.DataFrame:
    """Rank candidates with continuity first and cropland/distance second."""
    if mode == "good_crop":
        selected = candidates[candidates["good_continuity_and_crop"]].copy()
        columns = [
            "monthly_min_any_support",
            "monthly_q25_any_support",
            "monthly_mean_any_support",
            "annual_mean_daily_support",
            "cropland_fraction",
            "distance_from_tower_m",
        ]
        ascending = [False, False, False, False, False, True]
    elif mode == "crop_compromise":
        crop_qualified = candidates[
            candidates["cropland_fraction"] >= CROP_THRESHOLD
        ]
        if crop_qualified.empty:
            maximum_crop = float(candidates["cropland_fraction"].max())
            crop_qualified = candidates[
                candidates["cropland_fraction"] >= maximum_crop - 0.02
            ]
        selected = crop_qualified.copy()
        columns = [
            "monthly_min_any_support",
            "monthly_q25_any_support",
            "monthly_mean_any_support",
            "annual_mean_daily_support",
            "cropland_fraction",
            "distance_from_tower_m",
        ]
        ascending = [False, False, False, False, False, True]
    elif mode == "good":
        selected = candidates[candidates["good_continuity"]].copy()
        columns = [
            "monthly_min_any_support",
            "monthly_q25_any_support",
            "monthly_mean_any_support",
            "annual_mean_daily_support",
            "cropland_fraction",
            "distance_from_tower_m",
        ]
        ascending = [False, False, False, False, False, True]
    else:
        selected = candidates.copy()
        columns = [
            "monthly_min_any_support",
            "monthly_q25_any_support",
            "monthly_mean_any_support",
            "cropland_fraction",
            "annual_mean_daily_support",
            "distance_from_tower_m",
        ]
        ascending = [False, False, False, False, False, True]
    return selected.sort_values(columns, ascending=ascending)


def analyze_window_search_site(
    site_id: str,
    current_window: pd.Series,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, object]]:
    """Search adaptively for a continuous and cropland-rich dSMADI chip."""
    year = int(EVENTS[site_id]["year"])
    epsg = int(EVENTS[site_id]["utm_epsg"])
    tower_easting = float(current_window["tower_easting_m"])
    tower_northing = float(current_window["tower_northing_m"])
    maximum_radius = max(SEARCH_RADII_KM)
    grid = search_grid(
        tower_easting,
        tower_northing,
        epsg,
        maximum_radius,
    )
    dates = date_sequence(date(year, 1, 1), date(year, 12, 31))
    monthly_counts = np.zeros(
        (12, grid.height, grid.width),
        dtype=np.uint8,
    )
    monthly_days = np.asarray(
        [calendar.monthrange(year, month)[1] for month in range(1, 13)],
        dtype=np.int16,
    )
    for day in dates:
        values = read_values(
            dsmadi_path(site_id, day),
            grid,
            resampling=Resampling.bilinear,
        )
        monthly_counts[day.month - 1] += np.isfinite(values)
    crop_values = read_values(
        worldcover_path(site_id),
        grid,
        resampling=Resampling.nearest,
    )
    crop_mask = crop_values == CROP_CLASS

    selected_candidates = None
    selection_mode = "fallback"
    evaluated_radius = max(SEARCH_RADII_KM)
    for radius in SEARCH_RADII_KM:
        candidates = candidate_table(
            radius,
            monthly_counts,
            monthly_days,
            crop_mask,
            tower_easting,
            tower_northing,
            grid,
        )
        if candidates["good_continuity_and_crop"].any():
            selected_candidates = candidates
            selection_mode = "good_crop"
            evaluated_radius = radius
            break
    if selected_candidates is None:
        selected_candidates = candidate_table(
            evaluated_radius,
            monthly_counts,
            monthly_days,
            crop_mask,
            tower_easting,
            tower_northing,
            grid,
        )
        if selected_candidates["good_continuity"].any():
            selection_mode = "good"
    if selection_mode == "good_crop":
        recommended = rank_candidates(
            selected_candidates,
            "good_crop",
        ).iloc[0].copy()
    else:
        # If no candidate jointly clears both thresholds, preserve the user's
        # cropland requirement and report the continuity-only result separately.
        selection_mode = "crop_continuity_compromise"
        recommended = rank_candidates(
            selected_candidates,
            "crop_compromise",
        ).iloc[0].copy()
    if selected_candidates["good_continuity"].any():
        coverage_only = rank_candidates(
            selected_candidates,
            "good",
        ).iloc[0].copy()
    else:
        coverage_only = rank_candidates(
            selected_candidates,
            "fallback",
        ).iloc[0].copy()

    current_offset_easting = int(round(float(current_window["offset_easting_m"])))
    current_offset_northing = int(round(float(current_window["offset_northing_m"])))
    current_match = selected_candidates[
        (selected_candidates["offset_easting_m"] == current_offset_easting)
        & (selected_candidates["offset_northing_m"] == current_offset_northing)
    ]
    if current_match.empty:
        full_candidates = candidate_table(
            max(SEARCH_RADII_KM),
            monthly_counts,
            monthly_days,
            crop_mask,
            tower_easting,
            tower_northing,
            grid,
        )
        current_match = full_candidates[
            (full_candidates["offset_easting_m"] == current_offset_easting)
            & (full_candidates["offset_northing_m"] == current_offset_northing)
        ]
    current = current_match.iloc[0].copy()

    audit_rows = []
    for radius in SEARCH_RADII_KM:
        if radius > evaluated_radius:
            continue
        subset = selected_candidates[
            (selected_candidates["offset_easting_m"].abs() <= radius * 1000)
            & (selected_candidates["offset_northing_m"].abs() <= radius * 1000)
        ]
        crop_subset = subset[subset["cropland_fraction"] >= CROP_THRESHOLD]
        audit_rows.append(
            {
                "site_id": site_id,
                "year": year,
                "centre_search_width_km": radius * 2,
                "maximum_offset_km": radius,
                "candidate_count": len(subset),
                "good_continuity_candidate_count": int(
                    subset["good_continuity"].sum()
                ),
                "good_continuity_and_crop_candidate_count": int(
                    subset["good_continuity_and_crop"].sum()
                ),
                "maximum_cropland_fraction": float(
                    subset["cropland_fraction"].max()
                ),
                "best_minimum_monthly_support_all": float(
                    subset["monthly_min_any_support"].max()
                ),
                "best_minimum_monthly_support_crop_ge_60pct": (
                    float(crop_subset["monthly_min_any_support"].max())
                    if not crop_subset.empty
                    else np.nan
                ),
            }
        )

    transformer = Transformer.from_crs(
        f"EPSG:{epsg}",
        "EPSG:4326",
        always_xy=True,
    )
    comparison_rows = []
    comparison_windows = [
        ("current", current),
        ("recommended", recommended),
    ]
    if (
        int(coverage_only["offset_easting_m"])
        != int(recommended["offset_easting_m"])
        or int(coverage_only["offset_northing_m"])
        != int(recommended["offset_northing_m"])
    ):
        comparison_windows.append(("coverage_only", coverage_only))
    for label, selected in comparison_windows:
        longitude, latitude = transformer.transform(
            float(selected["centre_easting_m"]),
            float(selected["centre_northing_m"]),
        )
        comparison_rows.append(
            {
                "site_id": site_id,
                "year": year,
                "window": label,
                "selection_mode": (
                    "existing"
                    if label == "current"
                    else (
                        "continuity_only"
                        if label == "coverage_only"
                        else selection_mode
                    )
                ),
                "evaluated_search_radius_km": evaluated_radius,
                "centre_longitude": longitude,
                "centre_latitude": latitude,
                **{
                    column: selected[column]
                    for column in selected.index
                    if column not in {"row_start", "column_start"}
                },
            }
        )
    comparison = pd.DataFrame(comparison_rows)
    selected_candidates = selected_candidates.copy()
    selected_candidates.insert(0, "site_id", site_id)
    selected_candidates.insert(1, "year", year)
    plotting = {
        "site_id": site_id,
        "year": year,
        "grid": grid,
        "monthly_counts": monthly_counts,
        "monthly_days": monthly_days,
        "crop_mask": crop_mask,
        "candidates": selected_candidates,
        "current": current,
        "recommended": recommended,
        "coverage_only": coverage_only,
        "evaluated_radius": evaluated_radius,
        "selection_mode": selection_mode,
        "search_audit": pd.DataFrame(audit_rows),
    }
    return selected_candidates, comparison, plotting


def plot_window_search(
    plotting_by_site: dict[str, dict[str, object]],
    output_path: Path,
    dpi: int,
) -> None:
    """Plot search surfaces and monthly current-versus-recommended support."""
    figure, axes = plt.subplots(
        len(plotting_by_site),
        2,
        figsize=(11.5, 7.2),
        constrained_layout=True,
        gridspec_kw={"width_ratios": (1.15, 1)},
    )
    axes = np.atleast_2d(axes)
    cmap = LinearSegmentedColormap.from_list(
        "nejm_search",
        [NEJM["red"], NEJM["yellow"], "#F7F7F7", NEJM["blue"]],
    )
    image = None
    for row, (site_id, plotting) in enumerate(plotting_by_site.items()):
        candidates = plotting["candidates"]
        radius = int(plotting["evaluated_radius"])
        size = int(round(2 * radius * 1000 / RESOLUTION_M)) + 1
        surface = candidates["monthly_min_any_support"].to_numpy().reshape(
            size,
            size,
        )
        crop_surface = candidates["cropland_fraction"].to_numpy().reshape(
            size,
            size,
        )
        map_axis = axes[row, 0]
        image = map_axis.imshow(
            surface,
            origin="lower",
            extent=(-radius, radius, -radius, radius),
            vmin=0,
            vmax=1,
            cmap=cmap,
            interpolation="nearest",
        )
        crop_max = float(np.nanmax(crop_surface))
        contour_levels = [level for level in (0.40, 0.60, 0.80) if level < crop_max]
        if contour_levels:
            contours = map_axis.contour(
                np.linspace(-radius, radius, size),
                np.linspace(-radius, radius, size),
                crop_surface,
                levels=contour_levels,
                colors=[NEJM["green"]] * len(contour_levels),
                linewidths=0.7,
            )
            map_axis.clabel(contours, fmt=lambda value: f"crop {value:.0%}")
        current = plotting["current"]
        recommended = plotting["recommended"]
        map_axis.scatter(
            0,
            0,
            marker="*",
            s=75,
            color="#111111",
            edgecolor="white",
            linewidth=0.5,
            label="Flux tower",
            zorder=5,
        )
        map_axis.scatter(
            float(current["offset_easting_m"]) / 1000,
            float(current["offset_northing_m"]) / 1000,
            marker="s",
            s=36,
            facecolor="none",
            edgecolor=NEJM["red"],
            linewidth=1.3,
            label="Current centre",
            zorder=5,
        )
        map_axis.scatter(
            float(recommended["offset_easting_m"]) / 1000,
            float(recommended["offset_northing_m"]) / 1000,
            marker="o",
            s=38,
            color=NEJM["blue"],
            edgecolor="white",
            linewidth=0.6,
            label="Recommended centre",
            zorder=5,
        )
        map_axis.set_title(
            f"{site_id}: worst-month support across candidate 5 km chips"
        )
        map_axis.set_xlabel("Centre offset east of tower (km)")
        map_axis.set_ylabel("Centre offset north of tower (km)")
        map_axis.set_aspect("equal")
        map_axis.legend(loc="lower left", frameon=True)

        bar_axis = axes[row, 1]
        months = np.arange(1, 13)
        width = 0.38
        current_months = np.asarray(
            [float(current[f"month_{month:02d}_any_support"]) for month in months]
        )
        recommended_months = np.asarray(
            [
                float(recommended[f"month_{month:02d}_any_support"])
                for month in months
            ]
        )
        bar_axis.bar(
            months - width / 2,
            current_months * 100,
            width,
            color=NEJM["red"],
            alpha=0.60,
            label="Current",
        )
        bar_axis.bar(
            months + width / 2,
            recommended_months * 100,
            width,
            color=NEJM["blue"],
            alpha=0.60,
            label="Recommended",
        )
        bar_axis.axhline(
            GOOD_MONTHLY_SUPPORT * 100,
            color="#333333",
            linestyle="--",
            linewidth=0.8,
        )
        bar_axis.set_xticks(months, [calendar.month_abbr[month] for month in months])
        bar_axis.set_ylim(0, 105)
        bar_axis.set_ylabel("Monthly-composite area with data (%)")
        bar_axis.set_title(
            "Current vs recommended\n"
            f"crop: {float(current['cropland_fraction']):.0%} → "
            f"{float(recommended['cropland_fraction']):.0%}"
        )
        bar_axis.grid(axis="y", color="#D9D9D9", linewidth=0.5)
        bar_axis.legend(frameon=False, loc="lower right")
    if image is not None:
        colourbar = figure.colorbar(
            image,
            ax=axes[:, 0],
            location="bottom",
            fraction=0.035,
            pad=0.08,
            aspect=45,
        )
        colourbar.set_label("Minimum monthly-composite spatial support")
    figure.suptitle(
        "Adaptive dSMADI display-window search (continuity first; cropland secondary)",
        fontsize=11,
    )
    figure.savefig(output_path, dpi=dpi, bbox_inches="tight")
    figure.savefig(output_path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(figure)


def plot_window_spatial_monthly(
    plotting: dict[str, object],
    output_path: Path,
    dpi: int,
) -> None:
    """Plot monthly valid-day fractions in current and recommended chips."""
    cmap = LinearSegmentedColormap.from_list(
        "nejm_dsmadi_support",
        ["#F7F7F7", NEJM["yellow"], NEJM["blue"]],
    )
    figure, axes = plt.subplots(
        2,
        12,
        figsize=(15.5, 3.6),
        sharex=True,
        sharey=True,
        constrained_layout=True,
    )
    image = None
    for row, label in enumerate(("current", "recommended")):
        selected = plotting[label]
        row_start = int(selected["row_start"])
        column_start = int(selected["column_start"])
        for month in range(1, 13):
            support = plotting["monthly_counts"][
                month - 1,
                row_start:row_start + CHIP_CELLS,
                column_start:column_start + CHIP_CELLS,
            ] / plotting["monthly_days"][month - 1]
            axis = axes[row, month - 1]
            image = axis.imshow(
                support,
                vmin=0,
                vmax=1,
                cmap=cmap,
                origin="upper",
                extent=(0, 5, 0, 5),
                interpolation="nearest",
            )
            axis.set_xticks([])
            axis.set_yticks([])
            if row == 0:
                axis.set_title(calendar.month_abbr[month])
            if month == 1:
                axis.set_ylabel(label.capitalize())
            for spine in axis.spines.values():
                spine.set_linewidth(0.35)
                spine.set_color("#666666")
    if image is not None:
        colourbar = figure.colorbar(
            image,
            ax=axes,
            location="bottom",
            fraction=0.045,
            pad=0.06,
            aspect=60,
        )
        colourbar.set_label("Fraction of calendar days with finite dSMADI")
    figure.suptitle(
        f"{plotting['site_id']}, {plotting['year']}: spatial time series of current versus recommended 5 km chips",
        fontsize=11,
    )
    figure.savefig(output_path, dpi=dpi, bbox_inches="tight")
    figure.savefig(output_path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(figure)


def write_assumptions(output_dir: Path) -> None:
    """Write a machine-readable record of the pilot assumptions."""
    rows = [
        ("sg_current_window", "17 calendar days; centred ±8 days"),
        ("sg_pilot_window", "31 calendar days; centred ±15 days"),
        ("sg_polynomial", "quadratic"),
        ("sg_minimum_valid_observations", str(SG_MIN_VALID)),
        ("sg_bracketing", "at least one observation before and after centre"),
        ("sg_physical_range_kelvin", "250 to 350"),
        (
            "sg_missing_calendar_file_behavior",
            "copy the raw centre without filling when any window date is absent",
        ),
        (
            "landsat_sg_behavior",
            "unchanged current five-acquisition SG references",
        ),
        (
            "fused_sg31_metric",
            "attainable finite-input support; not a full rerun of prediction values",
        ),
        ("window_size", "5 km by 5 km at 100 m"),
        ("initial_center_search_area", "20 km by 20 km; offsets ±10 km"),
        ("adaptive_search_radii_km", ", ".join(map(str, SEARCH_RADII_KM))),
        ("good_continuity", "all 12 monthly composites have ≥90% spatial support"),
        ("preferred_cropland", "ESA WorldCover class 40 fraction ≥60%"),
    ]
    pd.DataFrame(rows, columns=["parameter", "value"]).to_csv(
        output_dir / "pilot_assumptions.csv",
        index=False,
    )


def compact_candidate_output(candidates: pd.DataFrame) -> pd.DataFrame:
    """Retain a reproducible 500 m lattice with monthly support details."""
    lattice = candidates[
        (candidates["offset_easting_m"] % 500 == 0)
        & (candidates["offset_northing_m"] % 500 == 0)
    ]
    continuity_top = rank_candidates(candidates, "fallback").head(2000)
    crop_top = candidates.sort_values(
        [
            "cropland_fraction",
            "monthly_min_any_support",
            "monthly_mean_any_support",
        ],
        ascending=[False, False, False],
    ).head(2000)
    output = pd.concat(
        [lattice, continuity_top, crop_top],
        ignore_index=True,
    ).drop_duplicates(
        ["site_id", "offset_easting_m", "offset_northing_m"]
    )
    columns = [
        "site_id",
        "year",
        "offset_easting_m",
        "offset_northing_m",
        "distance_from_tower_m",
        "centre_easting_m",
        "centre_northing_m",
        "cropland_fraction",
        "monthly_min_any_support",
        "monthly_q25_any_support",
        "monthly_mean_any_support",
        "annual_mean_daily_support",
        "months_at_least_90pct",
        "months_with_no_support",
        "search_radius_km",
        "good_continuity",
        "good_continuity_and_crop",
    ]
    columns.extend(
        f"month_{month:02d}_{metric}"
        for month in range(1, 13)
        for metric in ("any_support", "mean_daily_support")
    )
    return output[columns].sort_values(
        ["site_id", "offset_northing_m", "offset_easting_m"]
    )


def main() -> None:
    """Run the requested SG31 and adaptive-window pilots."""
    args = parse_args()
    configure_plotting()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.figure_dir.mkdir(parents=True, exist_ok=True)
    windows = pd.read_csv(CURRENT_WINDOW_PATH).set_index("site_id")
    write_assumptions(args.output_dir)

    if not args.skip_sg31:
        daily_tables = []
        monthly_tables = []
        summary_tables = []
        validation_tables = []
        holdout_tables = []
        sg_plotting: dict[str, dict[str, object]] = {}
        for site_id in args.sites:
            print(f"Running SG31 continuity pilot for {site_id}...", flush=True)
            daily, monthly, summary, validation, plotting = analyze_sg31_site(
                site_id,
                windows.loc[site_id],
            )
            daily_tables.append(daily)
            monthly_tables.append(monthly)
            summary_tables.append(summary)
            validation_tables.append(validation)
            holdout_tables.append(
                validate_sg_holdout_site(site_id, windows.loc[site_id])
            )
            sg_plotting[site_id] = plotting
            plot_sg31_spatial_monthly(
                plotting,
                args.figure_dir
                / f"sg31_spatial_monthly_{site_id}_{plotting['year']}.png",
                args.dpi,
            )
        pd.concat(daily_tables, ignore_index=True).to_csv(
            args.output_dir / "sg31_daily_continuity.csv",
            index=False,
        )
        pd.concat(monthly_tables, ignore_index=True).to_csv(
            args.output_dir / "sg31_monthly_continuity.csv",
            index=False,
        )
        pd.concat(summary_tables, ignore_index=True).to_csv(
            args.output_dir / "sg31_site_stage_summary.csv",
            index=False,
        )
        pd.concat(validation_tables, ignore_index=True).to_csv(
            args.output_dir / "fusion_support_formula_validation.csv",
            index=False,
        )
        pd.concat(holdout_tables, ignore_index=True).to_csv(
            args.output_dir / "sg_withheld_observation_validation.csv",
            index=False,
        )
        plot_sg31_daily(
            sg_plotting,
            args.figure_dir / "sg31_daily_continuity_pilot.png",
            args.dpi,
        )

    if not args.skip_window_search:
        candidate_tables = []
        comparison_tables = []
        audit_tables = []
        window_plotting: dict[str, dict[str, object]] = {}
        for site_id in args.sites:
            print(f"Searching dSMADI windows for {site_id}...", flush=True)
            candidates, comparison, plotting = analyze_window_search_site(
                site_id,
                windows.loc[site_id],
            )
            candidate_tables.append(compact_candidate_output(candidates))
            comparison_tables.append(comparison)
            audit_tables.append(plotting["search_audit"])
            window_plotting[site_id] = plotting
            plot_window_spatial_monthly(
                plotting,
                args.figure_dir
                / f"dsmadi_window_spatial_monthly_{site_id}_{plotting['year']}.png",
                args.dpi,
            )
        pd.concat(candidate_tables, ignore_index=True).to_csv(
            args.output_dir / "dsmadi_window_candidates.csv",
            index=False,
        )
        pd.concat(comparison_tables, ignore_index=True).to_csv(
            args.output_dir / "dsmadi_current_vs_recommended_windows.csv",
            index=False,
        )
        pd.concat(audit_tables, ignore_index=True).to_csv(
            args.output_dir / "dsmadi_search_radius_audit.csv",
            index=False,
        )
        plot_window_search(
            window_plotting,
            args.figure_dir / "dsmadi_adaptive_window_search.png",
            args.dpi,
        )

    print(f"Outputs written to {args.output_dir}", flush=True)


if __name__ == "__main__":
    main()
