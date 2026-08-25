#!/usr/bin/env python3
"""
Script: diagnose_lst_rtci_gaps.py
Objective: Attribute CH-Oe2 and US-Mo3 dSMADI gaps through the MOD21A1D, SG, fusion, and rTCI processing chain.
Author: Yi Yu, OpenAI Codex
Created: 2026-08-23
Last updated: 2026-08-25
Inputs: Global-workflow GeoTIFFs, climatologies, site metadata, and selected drought-story windows.
Outputs: Daily and monthly coverage CSVs, gap-attribution CSVs, summaries, and time-series spatial diagnostic figures.
Usage: python /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/diagnose_lst_rtci_gaps.py
Dependencies: numpy, pandas, matplotlib, rasterio, pyproj
"""

from __future__ import annotations

import argparse
import calendar
from dataclasses import dataclass
from datetime import date, timedelta
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
import rasterio
from affine import Affine
from rasterio.enums import Resampling
from rasterio.vrt import WarpedVRT


PROJECT_ROOT = Path("/g/data/ym05/agri_drought")
SCRATCH_ROOT = Path("/scratch/os22/yy4778/agri_drought/global")
WINDOW_PATH = (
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
    / "lst_rtci_gap_diagnosis"
)
DEFAULT_FIGURE_DIR = PROJECT_ROOT / "figures" / "global_transferability"

CHIP_SIZE_M = 5000
CHIP_RESOLUTION_M = 100
CHIP_CELLS = CHIP_SIZE_M // CHIP_RESOLUTION_M

EVENTS = {
    "CH-Oe2": {"year": 2022, "utm_epsg": 32632},
    "US-Mo3": {"year": 2023, "utm_epsg": 32615},
}

STAGES = (
    "raw_mod21",
    "sg_mod21",
    "fused_lst",
    "rtci",
    "dsmadi",
)
STAGE_LABELS = {
    "raw_mod21": "Raw MOD21 LST",
    "sg_mod21": "SG-filled MOD21 LST",
    "fused_lst": "Fused LST",
    "rtci": "rTCI",
    "dsmadi": "dSMADI",
}
STAGE_COLOURS = {
    "raw_mod21": "#BC3C29",
    "sg_mod21": "#0072B5",
    "fused_lst": "#E18727",
    "rtci": "#20854E",
    "dsmadi": "#7876B1",
}

CAUSES = (
    "missing_mod21_file",
    "unrecovered_mod21_pixel",
    "fusion_reference_support",
    "lst_climatology",
)
CAUSE_LABELS = {
    "missing_mod21_file": "Missing daily MOD21 file",
    "unrecovered_mod21_pixel": "MOD21 pixel not recovered by SG",
    "fusion_reference_support": "Fusion reference support",
    "lst_climatology": "LST climatology/range",
}
CAUSE_COLOURS = {
    "missing_mod21_file": "#BC3C29",
    "unrecovered_mod21_pixel": "#0072B5",
    "fusion_reference_support": "#E18727",
    "lst_climatology": "#20854E",
}


@dataclass(frozen=True)
class ChipGrid:
    """Exact 5 km drought-story chip grid used for diagnostic resampling."""

    crs: str
    transform: Affine
    width: int
    height: int
    tower_x_km: float
    tower_y_km: float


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


def date_sequence(start: date, end: date) -> list[date]:
    """Return inclusive daily dates."""
    return [
        start + timedelta(days=offset)
        for offset in range((end - start).days + 1)
    ]


def build_chip_grid(window_row: pd.Series, epsg: int) -> ChipGrid:
    """Build the selected 5 km by 5 km, 100 m UTM grid."""
    half_size = CHIP_SIZE_M / 2
    minimum_easting = float(window_row["centre_easting_m"]) - half_size
    maximum_northing = float(window_row["centre_northing_m"]) + half_size
    minimum_northing = float(window_row["centre_northing_m"]) - half_size
    transform = Affine(
        CHIP_RESOLUTION_M,
        0.0,
        minimum_easting,
        0.0,
        -CHIP_RESOLUTION_M,
        maximum_northing,
    )
    return ChipGrid(
        crs=f"EPSG:{epsg}",
        transform=transform,
        width=CHIP_CELLS,
        height=CHIP_CELLS,
        tower_x_km=(float(window_row["tower_easting_m"]) - minimum_easting)
        / 1000.0,
        tower_y_km=(float(window_row["tower_northing_m"]) - minimum_northing)
        / 1000.0,
    )


def raster_valid_mask(
    path: Path,
    grid: ChipGrid,
    *,
    mask_values: bool = False,
) -> np.ndarray:
    """Reproject one raster to the chip and return its nearest-neighbour mask."""
    if not path.exists():
        return np.zeros((grid.height, grid.width), dtype=bool)
    with rasterio.open(path) as source:
        with WarpedVRT(
            source,
            crs=grid.crs,
            transform=grid.transform,
            width=grid.width,
            height=grid.height,
            resampling=Resampling.nearest,
            dtype="float32",
            src_nodata=source.nodata,
            nodata=np.nan,
        ) as vrt:
            values = vrt.read(1, masked=True).filled(np.nan)
    if mask_values:
        return values == 1
    return np.isfinite(values)


def daily_paths(site_id: str, day: date) -> dict[str, Path]:
    """Return all LST-chain and SMADI-component paths for one day."""
    token = day.strftime("%Y%m%d")
    year = day.strftime("%Y")
    gapfill_root = (
        SCRATCH_ROOT
        / "prepared"
        / "fusion_inputs"
        / "moderate"
        / "modis_lst"
        / site_id
        / year
    )
    index_root = (
        SCRATCH_ROOT
        / "indices"
        / "highres"
        / "gapfilled"
        / "modis"
        / site_id
    )
    return {
        "raw_file": (
            SCRATCH_ROOT
            / "raw"
            / "gee"
            / "modis_lst"
            / site_id
            / year
            / f"modis_lst_{site_id}_{token}_0p001.tif"
        ),
        "raw_mod21": gapfill_root
        / f"modis_lst_{site_id}_{token}_raw_mask_0p001.tif",
        "sg_mod21": gapfill_root
        / f"modis_lst_{site_id}_{token}_sg_0p001.tif",
        "fused_lst": (
            SCRATCH_ROOT
            / "fused_gapfilled"
            / "lst"
            / site_id
            / year
            / f"fused_gapfilled_lst_{site_id}_{token}_0p001.tif"
        ),
        "fused_masked_lst": (
            SCRATCH_ROOT
            / "fused_masked"
            / "lst"
            / site_id
            / year
            / f"fused_masked_lst_{site_id}_{token}_0p001.tif"
        ),
        "rtci": index_root
        / "rtci"
        / year
        / f"rtci_highres_{site_id}_{token}.tif",
        "rsmci": index_root
        / "rsmci"
        / year
        / f"rsmci_highres_{site_id}_{token}.tif",
        "vci": index_root
        / "vci_lagged"
        / year
        / f"vci_lagged_highres_{site_id}_{token}.tif",
        "dsmadi": index_root
        / "smadi_log"
        / year
        / f"smadi_log_highres_{site_id}_{token}.tif",
    }


def climatology_paths(site_id: str, month: int) -> tuple[Path, Path]:
    """Return the high-resolution LST lower and upper monthly quantiles."""
    root = (
        SCRATCH_ROOT
        / "indices"
        / "climatology"
        / "highres"
        / "gapfilled"
        / "modis"
        / site_id
    )
    return (
        root / f"lst_month{month:02d}_q025.tif",
        root / f"lst_month{month:02d}_q975.tif",
    )


def climatology_valid_mask(site_id: str, month: int, grid: ChipGrid) -> np.ndarray:
    """Return pixels with finite, non-zero LST climatological ranges."""
    lower_path, upper_path = climatology_paths(site_id, month)
    if not lower_path.exists() or not upper_path.exists():
        return np.zeros((grid.height, grid.width), dtype=bool)
    with rasterio.open(lower_path) as lower_source, rasterio.open(
        upper_path
    ) as upper_source:
        with WarpedVRT(
            lower_source,
            crs=grid.crs,
            transform=grid.transform,
            width=grid.width,
            height=grid.height,
            resampling=Resampling.nearest,
            dtype="float32",
            src_nodata=lower_source.nodata,
            nodata=np.nan,
        ) as lower_vrt, WarpedVRT(
            upper_source,
            crs=grid.crs,
            transform=grid.transform,
            width=grid.width,
            height=grid.height,
            resampling=Resampling.nearest,
            dtype="float32",
            src_nodata=upper_source.nodata,
            nodata=np.nan,
        ) as upper_vrt:
            lower = lower_vrt.read(1, masked=True).filled(np.nan)
            upper = upper_vrt.read(1, masked=True).filled(np.nan)
    return np.isfinite(lower) & np.isfinite(upper) & (upper != lower)


def cause_masks(
    raw_file_present: bool,
    sg_mask: np.ndarray,
    fused_mask: np.ndarray,
    rtci_mask: np.ndarray,
) -> dict[str, np.ndarray]:
    """Partition every missing rTCI pixel through the upstream hierarchy."""
    full = np.ones_like(rtci_mask, dtype=bool)
    return {
        "missing_mod21_file": full & (not raw_file_present),
        "unrecovered_mod21_pixel": full
        & raw_file_present
        & ~sg_mask,
        "fusion_reference_support": sg_mask & ~fused_mask,
        "lst_climatology": fused_mask & ~rtci_mask,
    }


def analyze_site(
    site_id: str,
    window_row: pd.Series,
) -> tuple[
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    dict[str, object],
]:
    """Analyze one event year and return tables plus plotting arrays."""
    event = EVENTS[site_id]
    year = int(event["year"])
    grid = build_chip_grid(window_row, int(event["utm_epsg"]))
    dates = date_sequence(date(year, 1, 1), date(year, 12, 31))
    stage_arrays = {
        stage: np.zeros((len(dates), grid.height, grid.width), dtype=bool)
        for stage in STAGES
    }
    component_arrays = {
        component: np.zeros(
            (len(dates), grid.height, grid.width), dtype=bool
        )
        for component in ("rsmci", "vci")
    }
    daily_rows: list[dict[str, object]] = []
    cause_rows: list[dict[str, object]] = []
    raw_file_present_flags = np.zeros(len(dates), dtype=bool)
    validation_counts = {
        "raw_outside_sg": 0,
        "fused_outside_sg": 0,
        "rtci_outside_fused": 0,
        "rtci_expected_mismatch": 0,
        "dsmadi_component_mismatch": 0,
        "fused_masked_expected_mismatch": 0,
        "unclassified_rtci_missing": 0,
    }
    climatology_masks = {
        month: climatology_valid_mask(site_id, month, grid)
        for month in range(1, 13)
    }

    for index, day in enumerate(dates):
        paths = daily_paths(site_id, day)
        raw_file_present = paths["raw_file"].exists()
        raw_file_present_flags[index] = raw_file_present
        raw = raster_valid_mask(paths["raw_mod21"], grid, mask_values=True)
        sg = raster_valid_mask(paths["sg_mod21"], grid)
        fused = raster_valid_mask(paths["fused_lst"], grid)
        fused_masked = raster_valid_mask(paths["fused_masked_lst"], grid)
        rtci = raster_valid_mask(paths["rtci"], grid)
        rsmci = raster_valid_mask(paths["rsmci"], grid)
        vci = raster_valid_mask(paths["vci"], grid)
        dsmadi = raster_valid_mask(paths["dsmadi"], grid)

        masks = {
            "raw_mod21": raw,
            "sg_mod21": sg,
            "fused_lst": fused,
            "rtci": rtci,
            "dsmadi": dsmadi,
        }
        for stage, mask in masks.items():
            stage_arrays[stage][index] = mask
        component_arrays["rsmci"][index] = rsmci
        component_arrays["vci"][index] = vci

        expected_rtci = fused & climatology_masks[day.month]
        expected_dsmadi = rtci & rsmci & vci
        validation_counts["raw_outside_sg"] += int(
            np.count_nonzero(raw & ~sg)
        )
        validation_counts["fused_outside_sg"] += int(
            np.count_nonzero(fused & ~sg)
        )
        validation_counts["rtci_outside_fused"] += int(
            np.count_nonzero(rtci & ~fused)
        )
        validation_counts["rtci_expected_mismatch"] += int(
            np.count_nonzero(rtci != expected_rtci)
        )
        validation_counts["dsmadi_component_mismatch"] += int(
            np.count_nonzero(dsmadi != expected_dsmadi)
        )
        validation_counts["fused_masked_expected_mismatch"] += int(
            np.count_nonzero(fused_masked != (fused & raw))
        )

        day_causes = cause_masks(raw_file_present, sg, fused, rtci)
        missing_rtci = ~rtci
        classified = np.zeros_like(missing_rtci, dtype=bool)
        for cause, cause_mask in day_causes.items():
            classified |= cause_mask
            count = int(np.count_nonzero(cause_mask))
            cause_rows.append(
                {
                    "site_id": site_id,
                    "date": day.isoformat(),
                    "month": day.strftime("%Y-%m"),
                    "cause": cause,
                    "pixel_count": count,
                    "rtci_missing_pixel_count": int(
                        np.count_nonzero(missing_rtci)
                    ),
                }
            )
        validation_counts["unclassified_rtci_missing"] += int(
            np.count_nonzero(missing_rtci & ~classified)
        )

        raw_missing_on_present_file = (~raw) & raw_file_present
        sg_recovered = raw_missing_on_present_file & sg
        daily_rows.append(
            {
                "site_id": site_id,
                "date": day.isoformat(),
                "month": day.strftime("%Y-%m"),
                "raw_mod21_file_present": raw_file_present,
                **{
                    f"{stage}_valid_fraction": float(mask.mean())
                    for stage, mask in masks.items()
                },
                "rsmci_valid_fraction": float(rsmci.mean()),
                "vci_valid_fraction": float(vci.mean()),
                "fused_masked_lst_valid_fraction": float(
                    fused_masked.mean()
                ),
                "raw_missing_pixel_count_on_present_file": int(
                    np.count_nonzero(raw_missing_on_present_file)
                ),
                "sg_recovered_pixel_count": int(
                    np.count_nonzero(sg_recovered)
                ),
                "rtci_missing_pixel_count": int(
                    np.count_nonzero(missing_rtci)
                ),
                "dsmadi_missing_pixel_count": int(
                    np.count_nonzero(~dsmadi)
                ),
                "dsmadi_missing_with_rtci_missing": int(
                    np.count_nonzero((~dsmadi) & (~rtci))
                ),
                "dsmadi_missing_with_rsmci_missing": int(
                    np.count_nonzero((~dsmadi) & (~rsmci))
                ),
                "dsmadi_missing_with_vci_missing": int(
                    np.count_nonzero((~dsmadi) & (~vci))
                ),
            }
        )

    daily = pd.DataFrame(daily_rows)
    causes = pd.DataFrame(cause_rows)
    monthly_rows: list[dict[str, object]] = []
    monthly_maps: dict[str, dict[int, np.ndarray]] = {
        stage: {} for stage in STAGES
    }
    date_months = np.asarray([day.month for day in dates])
    for month in range(1, 13):
        selected = date_months == month
        month_days = int(np.count_nonzero(selected))
        row: dict[str, object] = {
            "site_id": site_id,
            "month": f"{year}-{month:02d}",
            "calendar_days": month_days,
            "raw_mod21_files_present": int(
                np.count_nonzero(raw_file_present_flags[selected])
            ),
        }
        for stage in STAGES:
            month_stack = stage_arrays[stage][selected]
            valid_day_fraction = month_stack.mean(axis=0)
            monthly_maps[stage][month] = valid_day_fraction
            row[f"{stage}_mean_valid_day_fraction"] = float(
                valid_day_fraction.mean()
            )
            row[f"{stage}_any_valid_day_fraction"] = float(
                month_stack.any(axis=0).mean()
            )
            row[f"{stage}_all_days_valid_fraction"] = float(
                month_stack.all(axis=0).mean()
            )
        monthly_rows.append(row)
    monthly = pd.DataFrame(monthly_rows)

    plotting = {
        "site_id": site_id,
        "year": year,
        "grid": grid,
        "dates": dates,
        "stage_arrays": stage_arrays,
        "monthly_maps": monthly_maps,
        "raw_file_present": raw_file_present_flags,
        "validation_counts": validation_counts,
    }
    return daily, monthly, causes, plotting


def aggregate_causes(causes: pd.DataFrame) -> pd.DataFrame:
    """Aggregate daily mutually exclusive rTCI gap causes by site and month."""
    grouped = (
        causes.groupby(["site_id", "month", "cause"], as_index=False)
        .agg(
            pixel_count=("pixel_count", "sum"),
            rtci_missing_pixel_count=("rtci_missing_pixel_count", "sum"),
        )
        .sort_values(["site_id", "month", "cause"])
    )
    grouped["fraction_of_rtci_missing"] = np.where(
        grouped["rtci_missing_pixel_count"] > 0,
        grouped["pixel_count"] / grouped["rtci_missing_pixel_count"],
        0.0,
    )
    return grouped


def summarize_sites(
    daily: pd.DataFrame,
    monthly_causes: pd.DataFrame,
    plotting_by_site: dict[str, dict[str, object]],
) -> pd.DataFrame:
    """Build concise event-year diagnostic summaries."""
    rows = []
    for site_id, selected in daily.groupby("site_id", sort=True):
        cause_selected = monthly_causes[monthly_causes["site_id"] == site_id]
        cause_totals = cause_selected.groupby("cause")["pixel_count"].sum()
        rtci_missing = int(selected["rtci_missing_pixel_count"].sum())
        dsmadi_missing = int(selected["dsmadi_missing_pixel_count"].sum())
        raw_missing = int(
            selected["raw_missing_pixel_count_on_present_file"].sum()
        )
        recovered = int(selected["sg_recovered_pixel_count"].sum())
        row = {
            "site_id": site_id,
            "year": int(plotting_by_site[site_id]["year"]),
            "calendar_days": len(selected),
            "missing_mod21_file_days": int(
                np.count_nonzero(~selected["raw_mod21_file_present"].to_numpy())
            ),
            "raw_mod21_mean_valid_fraction": float(
                selected["raw_mod21_valid_fraction"].mean()
            ),
            "sg_mod21_mean_valid_fraction": float(
                selected["sg_mod21_valid_fraction"].mean()
            ),
            "fused_lst_mean_valid_fraction": float(
                selected["fused_lst_valid_fraction"].mean()
            ),
            "fused_masked_lst_mean_valid_fraction": float(
                selected["fused_masked_lst_valid_fraction"].mean()
            ),
            "rtci_mean_valid_fraction": float(
                selected["rtci_valid_fraction"].mean()
            ),
            "dsmadi_mean_valid_fraction": float(
                selected["dsmadi_valid_fraction"].mean()
            ),
            "sg_recovery_fraction_of_raw_missing_pixels": (
                recovered / raw_missing if raw_missing else np.nan
            ),
            "rtci_missing_pixel_days": rtci_missing,
            "dsmadi_missing_pixel_days": dsmadi_missing,
            "dsmadi_missing_fraction_involving_rtci": (
                int(selected["dsmadi_missing_with_rtci_missing"].sum())
                / dsmadi_missing
                if dsmadi_missing
                else np.nan
            ),
            "dsmadi_missing_fraction_involving_rsmci": (
                int(selected["dsmadi_missing_with_rsmci_missing"].sum())
                / dsmadi_missing
                if dsmadi_missing
                else np.nan
            ),
            "dsmadi_missing_fraction_involving_vci": (
                int(selected["dsmadi_missing_with_vci_missing"].sum())
                / dsmadi_missing
                if dsmadi_missing
                else np.nan
            ),
        }
        for cause in CAUSES:
            count = int(cause_totals.get(cause, 0))
            row[f"rtci_missing_{cause}_fraction"] = (
                count / rtci_missing if rtci_missing else np.nan
            )
        row.update(
            {
                f"validation_{key}": value
                for key, value in plotting_by_site[site_id][
                    "validation_counts"
                ].items()
            }
        )
        rows.append(row)
    return pd.DataFrame(rows)


def configure_plot_style() -> None:
    """Apply the project Arial and restrained publication plotting style."""
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 8,
            "axes.titlesize": 9,
            "axes.labelsize": 9,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.fontsize": 8,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def contiguous_false_spans(dates: list[date], flags: np.ndarray):
    """Yield inclusive date spans where a daily-file flag is false."""
    start_index = None
    for index, present in enumerate(flags):
        if not present and start_index is None:
            start_index = index
        if present and start_index is not None:
            yield dates[start_index], dates[index - 1]
            start_index = None
    if start_index is not None:
        yield dates[start_index], dates[-1]


def plot_site_diagnostic(
    plotting: dict[str, object],
    daily: pd.DataFrame,
    monthly_causes: pd.DataFrame,
    output_base: Path,
    dpi: int,
) -> None:
    """Plot daily coverage, monthly causes, and monthly spatial support maps."""
    site_id = str(plotting["site_id"])
    year = int(plotting["year"])
    grid = plotting["grid"]
    dates = plotting["dates"]
    monthly_maps = plotting["monthly_maps"]
    raw_file_present = plotting["raw_file_present"]

    configure_plot_style()
    figure = plt.figure(figsize=(18, 10.5), constrained_layout=False)
    outer = figure.add_gridspec(
        3,
        1,
        height_ratios=(1.35, 0.85, 5.0),
        hspace=0.32,
        left=0.06,
        right=0.985,
        top=0.94,
        bottom=0.090,
    )

    daily_axis = figure.add_subplot(outer[0, 0])
    date_values = pd.to_datetime(daily["date"])
    for stage in STAGES:
        daily_axis.plot(
            date_values,
            daily[f"{stage}_valid_fraction"],
            color=STAGE_COLOURS[stage],
            linewidth=1.1,
            alpha=0.85,
            label=STAGE_LABELS[stage],
        )
    for span_start, span_end in contiguous_false_spans(
        dates,
        raw_file_present,
    ):
        daily_axis.axvspan(
            span_start - timedelta(hours=12),
            span_end + timedelta(hours=12),
            color="#BDBDBD",
            alpha=0.42,
            linewidth=0,
            zorder=0,
        )
    daily_axis.set_ylim(0, 1.02)
    daily_axis.set_ylabel("Valid chip fraction")
    daily_axis.set_xlim(date(year, 1, 1), date(year, 12, 31))
    daily_axis.xaxis.set_major_locator(mdates.MonthLocator())
    daily_axis.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
    daily_axis.grid(axis="y", color="#D9D9D9", linewidth=0.5)
    daily_axis.spines[["top", "right"]].set_visible(False)
    daily_axis.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, 1.27),
        ncol=5,
        frameon=False,
        handlelength=2.3,
        columnspacing=1.5,
    )
    daily_axis.text(
        0.995,
        0.04,
        "Grey = missing daily MOD21 file",
        transform=daily_axis.transAxes,
        ha="right",
        va="bottom",
        color="#666666",
        fontsize=7,
    )

    cause_axis = figure.add_subplot(outer[1, 0])
    selected_causes = monthly_causes[monthly_causes["site_id"] == site_id]
    month_labels = [f"{year}-{month:02d}" for month in range(1, 13)]
    bottoms = np.zeros(12, dtype=float)
    for cause in CAUSES:
        values = []
        for month_label in month_labels:
            row = selected_causes[
                (selected_causes["month"] == month_label)
                & (selected_causes["cause"] == cause)
            ]
            values.append(
                float(row["fraction_of_rtci_missing"].iloc[0])
                if len(row)
                else 0.0
            )
        values_array = np.asarray(values)
        cause_axis.bar(
            np.arange(1, 13),
            values_array,
            bottom=bottoms,
            width=0.75,
            color=CAUSE_COLOURS[cause],
            alpha=0.60,
            edgecolor="none",
            label=CAUSE_LABELS[cause],
        )
        bottoms += values_array
    cause_axis.set_xlim(0.4, 12.6)
    cause_axis.set_ylim(0, 1.02)
    cause_axis.set_ylabel("Share of missing rTCI")
    cause_axis.set_xticks(range(1, 13), [calendar.month_abbr[m] for m in range(1, 13)])
    cause_axis.spines[["top", "right"]].set_visible(False)
    cause_axis.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.30),
        ncol=4,
        frameon=False,
        columnspacing=1.4,
    )

    maps_grid = outer[2, 0].subgridspec(
        len(STAGES),
        12,
        hspace=0.08,
        wspace=0.04,
    )
    coverage_cmap = LinearSegmentedColormap.from_list(
        "nejm_blue_coverage",
        ("#FFFFFF", "#6F99AD", "#0072B5"),
    )
    coverage_cmap.set_bad("#E6E6E6")
    image = None
    for row_index, stage in enumerate(STAGES):
        for month_index, month in enumerate(range(1, 13)):
            axis = figure.add_subplot(maps_grid[row_index, month_index])
            values = np.ma.masked_where(
                monthly_maps[stage][month] == 0,
                monthly_maps[stage][month],
            )
            image = axis.imshow(
                values,
                origin="upper",
                extent=(0, 5, 0, 5),
                cmap=coverage_cmap,
                vmin=0,
                vmax=1,
                interpolation="nearest",
            )
            axis.plot(
                grid.tower_x_km,
                grid.tower_y_km,
                marker="D",
                markersize=2.4,
                markerfacecolor="white",
                markeredgecolor="black",
                markeredgewidth=0.35,
                linestyle="none",
            )
            axis.text(
                0.12,
                0.15,
                f"{monthly_maps[stage][month].mean() * 100:.0f}%",
                color="black",
                fontsize=5.3,
                ha="left",
                va="bottom",
                bbox={
                    "facecolor": "white",
                    "edgecolor": "none",
                    "alpha": 0.72,
                    "pad": 0.7,
                },
            )
            axis.set_xticks([])
            axis.set_yticks([])
            for spine in axis.spines.values():
                spine.set_color("#8C8C8C")
                spine.set_linewidth(0.35)
            if row_index == 0:
                axis.set_title(calendar.month_abbr[month], pad=2.0)
            if month_index == 0:
                axis.text(
                    -0.13,
                    0.5,
                    STAGE_LABELS[stage],
                    transform=axis.transAxes,
                    rotation=90,
                    ha="right",
                    va="center",
                    fontsize=8,
                )

    if image is None:
        raise RuntimeError("No spatial diagnostic image was created.")
    colorbar_axis = figure.add_axes((0.37, 0.035, 0.28, 0.014))
    colorbar = figure.colorbar(image, cax=colorbar_axis, orientation="horizontal")
    colorbar.set_label("Percentage of calendar days with valid data", labelpad=2)
    colorbar.set_ticks((0, 0.25, 0.5, 0.75, 1.0))
    colorbar.set_ticklabels(("0", "25", "50", "75", "100"))
    figure.suptitle(
        f"{site_id}, {year}: propagation of MOD21 LST gaps to rTCI and dSMADI",
        fontsize=13,
        fontweight="bold",
        y=0.982,
    )
    figure.text(
        0.985,
        0.014,
        "Numbers in maps are mean valid-day coverage; diamond marks tower.",
        ha="right",
        va="bottom",
        fontsize=6.5,
        color="#555555",
    )

    output_base.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_base.with_suffix(".png"), dpi=dpi, facecolor="white")
    figure.savefig(output_base.with_suffix(".pdf"), facecolor="white")
    plt.close(figure)


def main() -> int:
    """Run the event-window gap diagnosis and write all outputs."""
    args = parse_args()
    if args.dpi < 72:
        raise ValueError("--dpi must be at least 72.")
    if not WINDOW_PATH.exists():
        raise FileNotFoundError(f"Missing selected-window table: {WINDOW_PATH}")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.figure_dir.mkdir(parents=True, exist_ok=True)
    windows = pd.read_csv(WINDOW_PATH)

    daily_tables = []
    monthly_tables = []
    cause_tables = []
    plotting_by_site: dict[str, dict[str, object]] = {}
    for site_id in args.sites:
        selected = windows[windows["site_id"] == site_id]
        if len(selected) != 1:
            raise ValueError(f"Expected one drought-story window for {site_id}.")
        print(f"Analyzing {site_id}...", flush=True)
        daily, monthly, causes, plotting = analyze_site(
            site_id,
            selected.iloc[0],
        )
        daily_tables.append(daily)
        monthly_tables.append(monthly)
        cause_tables.append(causes)
        plotting_by_site[site_id] = plotting

    daily_all = pd.concat(daily_tables, ignore_index=True)
    monthly_all = pd.concat(monthly_tables, ignore_index=True)
    causes_all = pd.concat(cause_tables, ignore_index=True)
    monthly_causes = aggregate_causes(causes_all)
    summary = summarize_sites(daily_all, monthly_causes, plotting_by_site)

    daily_all.to_csv(args.output_dir / "daily_stage_coverage.csv", index=False)
    monthly_all.to_csv(
        args.output_dir / "monthly_stage_coverage.csv",
        index=False,
    )
    monthly_causes.to_csv(
        args.output_dir / "monthly_rtci_gap_causes.csv",
        index=False,
    )
    summary.to_csv(args.output_dir / "site_summary.csv", index=False)

    for site_id in args.sites:
        year = EVENTS[site_id]["year"]
        print(f"Plotting {site_id}...", flush=True)
        plot_site_diagnostic(
            plotting_by_site[site_id],
            daily_all[daily_all["site_id"] == site_id].reset_index(drop=True),
            monthly_causes,
            args.figure_dir
            / f"lst_rtci_gap_diagnosis_{site_id}_{year}",
            args.dpi,
        )

    print(summary.to_string(index=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
