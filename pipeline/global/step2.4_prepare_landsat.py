#!/usr/bin/env python3
"""
Script: step2.4_prepare_landsat.py
Objective: Derive Landsat NDVI and LST for the target path and row of one site and align them to the 0.001 degree grid.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-06-20
Last updated: 2026-12-25
Inputs: Raw Landsat scenes and inventories of step 1.2, and an optional list of pair dates.
Outputs: <scratch_root>/prepared/landsat/<site>/<ndvi|lst>/ and <scratch_root>/inventory/prepared/.
Usage: python pipeline/global/step2.4_prepare_landsat.py --site-id US-Mo3 [--dry-run-selection] [--overwrite]
Dependencies: numpy, pyyaml, rasterio
"""

from __future__ import annotations

import argparse
import csv
from datetime import date
import math
import os
from pathlib import Path
import shutil
import sys

import numpy as np
import rasterio
from rasterio.warp import Resampling, reproject

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "functions"))

from gee_products import (  # noqa: E402
    LANDSAT_LST_OFFSET,
    LANDSAT_LST_SCALE,
    LANDSAT_SR_OFFSET,
    LANDSAT_SR_SCALE,
)
from global_common import (  # noqa: E402
    DOWNLOAD_END,
    DOWNLOAD_START,
    GridSpec,
    Site,
    atomic_write_csv,
    get_site,
    landsat_scene_matches_wrs,
    landsat_wrs_from_scene_id,
    load_config,
    target_landsat_wrs,
)


CONFIG_PATH = ROOT / "workflow_config.yaml"
PROCESSING_VERSION = "landsat_c2_l2_target_wrs_0p001_v2"
INVENTORY_FIELDS = [
    "site_id",
    "product",
    "date",
    "scene_id",
    "wrs_path",
    "wrs_row",
    "source_path",
    "native_path",
    "aligned_path",
    "status",
    "message",
    "valid_fraction",
    "processing_version",
]
PAIR_FIELDS = [
    "site_id",
    "product",
    "date",
    "source_scene_before",
    "source_scene_after",
    "wrs_path",
    "wrs_row",
    "weight_before",
    "weight_after",
    "output_path",
    "status",
    "message",
    "processing_version",
]


def derive_landsat_arrays(
    red_dn: np.ndarray,
    nir_dn: np.ndarray,
    st_dn: np.ndarray,
    qa_pixel: np.ndarray,
    lst_range: tuple[float, float] = (250.0, 350.0),
) -> tuple[np.ndarray, np.ndarray]:
    """Scale valid Landsat C2 L2 DNs and derive clear-pixel NDVI and LST."""
    lst_min, lst_max = (float(value) for value in lst_range)
    if not np.isfinite([lst_min, lst_max]).all() or lst_min >= lst_max:
        raise ValueError("lst_range must contain increasing finite bounds.")
    red = red_dn.astype(np.float64) * LANDSAT_SR_SCALE + LANDSAT_SR_OFFSET
    nir = nir_dn.astype(np.float64) * LANDSAT_SR_SCALE + LANDSAT_SR_OFFSET
    st = st_dn.astype(np.float64) * LANDSAT_LST_SCALE + LANDSAT_LST_OFFSET
    qa_finite = np.isfinite(qa_pixel)
    qa_safe = np.where(qa_finite, qa_pixel, 63).astype(np.uint16)
    clear = qa_finite & ((qa_safe & 0b111111) == 0)
    denominator = nir + red
    ndvi = np.full(red.shape, np.nan, dtype=np.float32)
    valid_ndvi = (
        clear
        & np.isfinite(red_dn)
        & np.isfinite(nir_dn)
        & (red_dn > 0)
        & (nir_dn > 0)
        & np.isfinite(red)
        & np.isfinite(nir)
        & (denominator != 0)
    )
    ndvi[valid_ndvi] = (
        (nir[valid_ndvi] - red[valid_ndvi])
        / denominator[valid_ndvi]
    ).astype(np.float32)
    ndvi[(ndvi < -1.0) | (ndvi > 1.0)] = np.nan
    lst = np.full(st.shape, np.nan, dtype=np.float32)
    valid_lst = (
        clear
        & np.isfinite(st_dn)
        & (st_dn > 0)
        & np.isfinite(st)
        & (st >= lst_min)
        & (st <= lst_max)
    )
    lst[valid_lst] = st[valid_lst].astype(np.float32)
    return ndvi, lst


def _single_band_profile(source: rasterio.DatasetReader) -> dict:
    profile = source.profile.copy()
    profile.update(
        driver="GTiff",
        count=1,
        dtype="float32",
        nodata=np.nan,
        compress="deflate",
        predictor=3,
    )
    return profile


def write_native_product(
    output_path: Path,
    source: rasterio.DatasetReader,
    values: np.ndarray,
    product: str,
    scene_id: str,
    scene_date: str,
    wrs_path: int,
    wrs_row: int,
) -> None:
    """Write one derived field on the downloaded 30 m grid."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = output_path.with_suffix(".part.tif")
    with rasterio.open(
        temporary,
        "w",
        **_single_band_profile(source),
    ) as destination:
        destination.write(values.astype(np.float32), 1)
        destination.set_band_description(1, product)
        destination.update_tags(
            processing_version=PROCESSING_VERSION,
            scene_id=scene_id,
            scene_date=scene_date,
            product=product,
            wrs_path=f"{wrs_path:03d}",
            wrs_row=f"{wrs_row:03d}",
            source_resolution_m=30,
        )
    os.replace(temporary, output_path)


def align_continuous_raster(
    source_path: Path,
    output_path: Path,
    site: Site,
    product: str,
    scene_id: str,
    scene_date: str,
    wrs_path: int,
    wrs_row: int,
) -> None:
    """Bilinearly align a continuous Landsat field to the exact 0.001 grid."""
    grid = GridSpec.for_site(site, 0.001)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = output_path.with_suffix(".part.tif")
    with rasterio.open(source_path) as source:
        profile = source.profile.copy()
        profile.update(
            driver="GTiff",
            width=grid.width,
            height=grid.height,
            count=1,
            dtype="float32",
            crs=grid.crs,
            transform=grid.transform,
            nodata=np.nan,
            compress="deflate",
            predictor=3,
            tiled=True,
            blockxsize=256,
            blockysize=256,
        )
        with rasterio.open(temporary, "w", **profile) as destination:
            reproject(
                source=rasterio.band(source, 1),
                destination=rasterio.band(destination, 1),
                src_transform=source.transform,
                src_crs=source.crs,
                src_nodata=source.nodata,
                dst_transform=grid.transform,
                dst_crs=grid.crs,
                dst_nodata=np.nan,
                resampling=Resampling.bilinear,
                init_dest_nodata=True,
            )
            destination.set_band_description(1, product)
            destination.update_tags(
                processing_version=PROCESSING_VERSION,
                scene_id=scene_id,
                scene_date=scene_date,
                product=product,
                wrs_path=f"{wrs_path:03d}",
                wrs_row=f"{wrs_row:03d}",
                target_resolution_degrees=0.001,
                resampling_method="bilinear",
            )
    os.replace(temporary, output_path)


def raster_valid_fraction(path: Path) -> float:
    """Return the finite fraction of a one-band raster."""
    with rasterio.open(path) as source:
        values = source.read(1)
    return float(np.count_nonzero(np.isfinite(values)) / values.size)


def collect_raw_scene_rows(
    inventory_root: Path,
    site_id: str,
    start: date,
    end: date,
) -> list[dict]:
    """Collect all unique successful Landsat scene records for an interval."""
    records: dict[str, dict] = {}
    for path in sorted(inventory_root.glob(f"landsat_{site_id}_*.csv")):
        with path.open(newline="", encoding="utf-8-sig") as handle:
            for row in csv.DictReader(handle):
                if row.get("status") not in {"downloaded", "skipped_valid"}:
                    continue
                scene_date = date.fromisoformat(row["date"])
                if start <= scene_date <= end:
                    records[row["scene_id"]] = row
    return sorted(
        records.values(),
        key=lambda row: (row["date"], row["scene_id"]),
    )


def select_target_wrs_rows(
    rows: list[dict],
    wrs_path: int,
    wrs_row: int,
) -> list[dict]:
    """Select an exact WRS path/row and require one acquisition per date."""
    selected = [
        row
        for row in rows
        if landsat_scene_matches_wrs(
            row["scene_id"],
            wrs_path,
            wrs_row,
        )
    ]
    dates = [row["date"] for row in selected]
    if len(dates) != len(set(dates)):
        duplicates = sorted(
            day for day in set(dates) if dates.count(day) > 1
        )
        raise ValueError(
            "Target Landsat WRS sequence contains duplicate acquisition "
            f"dates: {', '.join(duplicates)}"
        )
    return selected


def read_raw_scene_rows(
    inventory_root: Path,
    site_id: str,
    start: date,
    end: date,
    wrs_path: int,
    wrs_row: int,
) -> list[dict]:
    """Collect unique successful target-WRS scene records for an interval."""
    return select_target_wrs_rows(
        collect_raw_scene_rows(
            inventory_root,
            site_id,
            start,
            end,
        ),
        wrs_path,
        wrs_row,
    )


def valid_prepared_product(
    path: Path,
    site: Site,
    product: str,
    wrs_path: int,
    wrs_row: int,
) -> bool:
    """Validate one restartable aligned target-WRS Landsat product."""
    if not path.exists():
        return False
    grid = GridSpec.for_site(site, 0.001)
    lower, upper = (
        (-1.0, 1.0) if product == "ndvi" else (250.0, 350.0)
    )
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
                or source.count != 1
                or source.dtypes[0] != "float32"
                or source.descriptions != (product,)
            ):
                return False
            tags = source.tags()
            if (
                tags.get("processing_version") != PROCESSING_VERSION
                or tags.get("wrs_path") != f"{wrs_path:03d}"
                or tags.get("wrs_row") != f"{wrs_row:03d}"
            ):
                return False
            for _, window in source.block_windows(1):
                values = source.read(1, window=window, masked=True)
                finite = np.asarray(values.compressed())
                finite = finite[np.isfinite(finite)]
                if (
                    finite.size
                    and (finite.min() < lower or finite.max() > upper)
                ):
                    return False
    except (OSError, ValueError):
        return False
    return True


def derive_scene(
    row: dict,
    site: Site,
    output_root: Path,
    overwrite: bool,
    wrs_path: int,
    wrs_row: int,
    lst_range: tuple[float, float],
) -> list[dict]:
    """Derive and align both NDVI and LST for one raw scene."""
    source_path = Path(row["native_path"])
    scene_id = row["scene_id"]
    scene_date = row["date"]
    actual_wrs = landsat_wrs_from_scene_id(scene_id)
    if actual_wrs != (wrs_path, wrs_row):
        raise ValueError(
            f"{scene_id} is WRS {actual_wrs[0]:03d}/{actual_wrs[1]:03d}; "
            f"expected {wrs_path:03d}/{wrs_row:03d}."
        )
    products = ("ndvi", "lst")
    paths = {
        product: (
            output_root
            / site.site_id
            / product
            / "native"
            / f"{product}_{site.site_id}_{scene_date}_{scene_id}.tif",
            output_root
            / site.site_id
            / product
            / "aligned"
            / f"{product}_{site.site_id}_{scene_date}_{scene_id}_0p001.tif",
        )
        for product in products
    }
    if (
        not overwrite
        and all(
            native.exists()
            and valid_prepared_product(
                aligned,
                site,
                product,
                wrs_path,
                wrs_row,
            )
            for product, (native, aligned) in paths.items()
        )
    ):
        return [
            {
                "site_id": site.site_id,
                "product": product,
                "date": scene_date,
                "scene_id": scene_id,
                "wrs_path": f"{wrs_path:03d}",
                "wrs_row": f"{wrs_row:03d}",
                "source_path": str(source_path),
                "native_path": str(paths[product][0]),
                "aligned_path": str(paths[product][1]),
                "status": "skipped_valid",
                "message": "ok",
                "valid_fraction": raster_valid_fraction(paths[product][1]),
                "processing_version": PROCESSING_VERSION,
            }
            for product in products
        ]
    with rasterio.open(source_path) as source:
        descriptions = {
            name: index
            for index, name in enumerate(source.descriptions, start=1)
        }
        required = {"SR_B4", "SR_B5", "ST_B10", "QA_PIXEL"}
        if not required.issubset(descriptions):
            raise ValueError(
                f"{source_path} lacks {sorted(required - descriptions)}."
            )
        arrays = [
            source.read(descriptions[name])
            for name in ("SR_B4", "SR_B5", "ST_B10", "QA_PIXEL")
        ]
        ndvi, lst = derive_landsat_arrays(*arrays, lst_range=lst_range)
        for product, values in (("ndvi", ndvi), ("lst", lst)):
            native, _ = paths[product]
            write_native_product(
                native,
                source,
                values,
                product,
                scene_id,
                scene_date,
                wrs_path,
                wrs_row,
            )
    rows = []
    for product in products:
        native, aligned = paths[product]
        align_continuous_raster(
            native,
            aligned,
            site,
            product,
            scene_id,
            scene_date,
            wrs_path,
            wrs_row,
        )
        rows.append(
            {
                "site_id": site.site_id,
                "product": product,
                "date": scene_date,
                "scene_id": scene_id,
                "wrs_path": f"{wrs_path:03d}",
                "wrs_row": f"{wrs_row:03d}",
                "source_path": str(source_path),
                "native_path": str(native),
                "aligned_path": str(aligned),
                "status": "derived",
                "message": "ok",
                "valid_fraction": raster_valid_fraction(aligned),
                "processing_version": PROCESSING_VERSION,
            }
        )
    return rows


def interpolate_pair_date(
    product: str,
    target_date: date,
    scene_rows: list[dict],
    output_path: Path,
) -> dict:
    """Interpolate one pair-support raster without temporal extrapolation."""
    valid = sorted(
        (
            row
            for row in scene_rows
            if row["product"] == product
            and row["status"] in {"derived", "skipped_valid"}
        ),
        key=lambda row: (row["date"], row["scene_id"]),
    )
    before = [
        row for row in valid if date.fromisoformat(row["date"]) <= target_date
    ]
    after = [
        row for row in valid if date.fromisoformat(row["date"]) >= target_date
    ]
    if not before or not after:
        return {
            "status": "outside_scene_support",
            "message": "no temporal extrapolation",
        }
    first = before[-1]
    second = after[0]
    first_date = date.fromisoformat(first["date"])
    second_date = date.fromisoformat(second["date"])
    if first_date == second_date:
        weight_first = 1.0
        weight_second = 0.0
    else:
        weight_second = (
            (target_date - first_date).days
            / (second_date - first_date).days
        )
        weight_first = 1.0 - weight_second
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(first["aligned_path"]) as source_first:
        profile = source_first.profile.copy()
        values_first = source_first.read(1)
        if weight_second == 0:
            values = values_first
        else:
            with rasterio.open(second["aligned_path"]) as source_second:
                values_second = source_second.read(1)
            both = np.isfinite(values_first) & np.isfinite(values_second)
            values = np.full(values_first.shape, np.nan, dtype=np.float32)
            values[both] = (
                weight_first * values_first[both]
                + weight_second * values_second[both]
            )
        temporary = output_path.with_suffix(".part.tif")
        with rasterio.open(temporary, "w", **profile) as destination:
            destination.write(values.astype(np.float32), 1)
            destination.set_band_description(1, product)
            destination.update_tags(
                processing_version=PROCESSING_VERSION,
                interpolation="linear_temporal_pair_support",
                source_scene_before=first["scene_id"],
                source_scene_after=second["scene_id"],
                wrs_path=first["wrs_path"],
                wrs_row=first["wrs_row"],
                weight_before=weight_first,
                weight_after=weight_second,
            )
        os.replace(temporary, output_path)
    return {
        "status": "interpolated",
        "message": "ok",
        "source_scene_before": first["scene_id"],
        "source_scene_after": second["scene_id"],
        "weight_before": weight_first,
        "weight_after": weight_second,
    }


def read_pair_dates(path: Path) -> list[date]:
    """Read ISO dates from a one-column text or CSV file."""
    dates = []
    with path.open(encoding="utf-8-sig") as handle:
        for line in handle:
            token = line.strip().split(",")[0]
            if not token or token.lower() == "date":
                continue
            dates.append(date.fromisoformat(token))
    return sorted(set(dates))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site-id", required=True)
    parser.add_argument("--start-date", type=date.fromisoformat, default=DOWNLOAD_START)
    parser.add_argument("--end-date", type=date.fromisoformat, default=DOWNLOAD_END)
    parser.add_argument("--pair-dates-file", type=Path)
    parser.add_argument("--dry-run-selection", action="store_true")
    parser.add_argument("--overwrite", action="store_true")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    if args.start_date > args.end_date:
        raise ValueError("--start-date must not follow --end-date.")
    config = load_config(CONFIG_PATH)
    site = get_site(Path(config["paths"]["site_table"]), args.site_id)
    scratch_root = Path(config["paths"]["scratch_root"])
    raw_inventory_root = scratch_root / "inventory" / "raw"
    output_root = scratch_root / "prepared" / "landsat"
    wrs_path, wrs_row = target_landsat_wrs(site)
    all_scene_rows = collect_raw_scene_rows(
        raw_inventory_root,
        site.site_id,
        args.start_date,
        args.end_date,
    )
    scene_rows = select_target_wrs_rows(
        all_scene_rows,
        wrs_path,
        wrs_row,
    )
    print(
        f"SELECTION site={site.site_id} target_wrs="
        f"{wrs_path:03d}/{wrs_row:03d} total={len(all_scene_rows)} "
        f"selected={len(scene_rows)} "
        f"excluded={len(all_scene_rows) - len(scene_rows)}",
        flush=True,
    )
    if args.dry_run_selection:
        return 0
    lst_range = (
        float(config["fusion"]["lst_min"]),
        float(config["fusion"]["lst_max"]),
    )
    derived = []
    failures = 0
    for row in scene_rows:
        try:
            derived.extend(
                derive_scene(
                    row,
                    site,
                    output_root,
                    args.overwrite,
                    wrs_path,
                    wrs_row,
                    lst_range,
                )
            )
        except Exception as error:
            failures += 1
            for product in ("ndvi", "lst"):
                derived.append(
                    {
                        "site_id": site.site_id,
                        "product": product,
                        "date": row["date"],
                        "scene_id": row["scene_id"],
                        "wrs_path": f"{wrs_path:03d}",
                        "wrs_row": f"{wrs_row:03d}",
                        "source_path": row["native_path"],
                        "native_path": "",
                        "aligned_path": "",
                        "status": "failed",
                        "message": str(error),
                        "valid_fraction": math.nan,
                        "processing_version": PROCESSING_VERSION,
                    }
                )
    inventory_root = scratch_root / "inventory" / "prepared"
    for product in ("ndvi", "lst"):
        product_rows = [
            row for row in derived if row["product"] == product
        ]
        atomic_write_csv(
            product_rows,
            inventory_root
            / f"landsat_{product}_{site.site_id}_{args.start_date:%Y%m%d}_"
            f"{args.end_date:%Y%m%d}.csv",
            INVENTORY_FIELDS,
        )

    if args.pair_dates_file:
        pair_rows = []
        for product in ("ndvi", "lst"):
            for target_date in read_pair_dates(args.pair_dates_file):
                output_path = (
                    output_root
                    / site.site_id
                    / product
                    / "pair_support"
                    / f"{product}_{site.site_id}_{target_date}_0p001.tif"
                )
                result = interpolate_pair_date(
                    product,
                    target_date,
                    derived,
                    output_path,
                )
                pair_rows.append(
                    {
                        "site_id": site.site_id,
                        "product": product,
                        "date": target_date.isoformat(),
                        "source_scene_before": result.get(
                            "source_scene_before",
                            "",
                        ),
                        "source_scene_after": result.get(
                            "source_scene_after",
                            "",
                        ),
                        "wrs_path": f"{wrs_path:03d}",
                        "wrs_row": f"{wrs_row:03d}",
                        "weight_before": result.get("weight_before", ""),
                        "weight_after": result.get("weight_after", ""),
                        "output_path": (
                            str(output_path)
                            if result["status"] == "interpolated"
                            else ""
                        ),
                        "status": result["status"],
                        "message": result["message"],
                        "processing_version": PROCESSING_VERSION,
                    }
                )
        atomic_write_csv(
            pair_rows,
            inventory_root
            / f"landsat_pair_support_{site.site_id}.csv",
            PAIR_FIELDS,
        )
    print(
        f"{site.site_id}: {len(scene_rows)} source scenes, "
        f"{len(derived)} product rows, {failures} failed scenes."
    )
    return 1 if failures else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)
