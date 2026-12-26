#!/usr/bin/env python3
"""
Script: test_moderate_chain.py
Objective: Run run_site.py for the 5 km index of a synthetic site and compare it with values calculated with numpy.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-25
Last updated: 2026-12-25
Inputs: Synthetic daily rasters of one year and a copy of the workflow with a shorter period.
Outputs: Test results of pytest.
Usage: python -m pytest pipeline/global/tests/test_moderate_chain.py
Dependencies: pytest, numpy, rasterio, and the packages of steps 2.1, 3.1, 3.2, 5.1 (R), and 7.1
"""

import csv
from datetime import date, timedelta
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

import numpy as np
import pytest
import rasterio

from gee_products import PRODUCT_SPECS
from global_common import GridSpec, get_site


ROOT = Path(__file__).resolve().parents[1]
DATES = {
    "download_start": date(2019, 12, 1),
    "download_end": date(2021, 1, 31),
    "analysis_start": date(2020, 1, 1),
    "analysis_end": date(2020, 12, 31),
}
LAG = timedelta(days=14)
SITE_ID = "Test1"
# Values between 0 and 1 that differ between the pixels.
PATTERN = np.arange(400, dtype=np.float64).reshape(20, 20) / 399.0
# To keep the test short, every day has data in these months and only a few days in the others.
FULL_MONTHS = (6, 7, 8)
# LST and NDVI pixels are missing on one day.
GAP_DAY = date(2020, 7, 10)


def days_between(start: date, end: date) -> list[date]:
    return [start + timedelta(days=offset) for offset in range((end - start).days + 1)]


def observed(product: str, day: date) -> bool:
    """Tell whether a day has an image. NDVI is read 14 days after soil moisture and LST."""
    first = 15 if product == "modis_ndvi" else 1
    return day.month in FULL_MONTHS or first <= day.day < first + 4


def true_value(product: str, day: date) -> np.ndarray:
    """A quadratic curve over the period, which the quadratic gap filling meets exactly."""
    period = (DATES["download_end"] - DATES["download_start"]).days
    time = (day - DATES["download_start"]).days / period
    low, height, peak, spread = {
        "smap": (0.10, 0.20, 0.5, 0.05),
        "modis_lst": (285.0, 25.0, 0.45, 3.0),
        "modis_ndvi": (0.2, 0.5, 0.6, 0.1),
    }[product]
    return low + height * (1.0 - 4.0 * (time - peak) ** 2) + spread * PATTERN


def expected_index(day: date) -> np.ndarray:
    """Calculate the SMADI of one day from the definition of the paper."""

    def condition(product: str, value_day: date) -> np.ndarray:
        month = [
            true_value(product, other)
            for other in days_between(DATES["analysis_start"], DATES["analysis_end"])
            if other.month == value_day.month and observed(product, other)
        ]
        lower, upper = np.percentile(month, [2.5, 97.5], axis=0)
        return (true_value(product, value_day) - lower) / (upper - lower)

    rsmci = np.clip(1.0 - condition("smap", day), 0.025, 0.975)
    rtci = np.clip(condition("modis_lst", day), 0.025, 0.975)
    vci = np.clip(condition("modis_ndvi", day + LAG), 0.025, 0.975)
    return np.log(rsmci * rtci / vci + 1.0) / np.log(40.0)


def write_downloads(work: Path, site) -> None:
    """Write the daily 0.05 degree rasters and the inventories that step 1.2 would leave."""
    grid = GridSpec.for_site(site, 0.05)
    for product in ("smap", "modis_lst", "modis_ndvi"):
        spec = PRODUCT_SPECS[product]
        folder = work / "raw" / "gee" / product / site.site_id
        folder.mkdir(parents=True)
        rows = []
        for day in days_between(DATES["download_start"], DATES["download_end"]):
            row = {
                "site_id": site.site_id,
                "product": product,
                "date": day.isoformat(),
                "moderate_path": "",
                "status": "missing_source",
                "processing_version": f"{spec.processing_version}_to_0p05_v1",
            }
            rows.append(row)
            if not observed(product, day):
                continue
            values = true_value(product, day)
            if (product, day) in {("modis_lst", GAP_DAY), ("modis_ndvi", GAP_DAY + LAG)}:
                values[:3, :] = np.nan
            path = folder / f"{product}_{site.site_id}_{day:%Y%m%d}_0p05.tif"
            with rasterio.open(
                path, "w", driver="GTiff", width=grid.width, height=grid.height,
                count=len(spec.output_bands), dtype="float32", crs=grid.crs,
                transform=grid.transform, nodata=np.nan,
            ) as dataset:
                for number, band in enumerate(spec.output_bands, start=1):
                    # Only the first band is an input; the others must not reach the index.
                    layer = values if number == 1 else np.zeros_like(values)
                    dataset.write(layer.astype("float32"), number)
                    dataset.set_band_description(number, band)
            row.update(moderate_path=str(path), status="downloaded")
        inventory = work / "inventory" / "raw" / f"{product}_{site.site_id}_2020.csv"
        inventory.parent.mkdir(parents=True, exist_ok=True)
        with inventory.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


@pytest.fixture
def workflow(tmp_path) -> Path:
    """Copy the workflow and shorten its period."""
    copy = tmp_path / "repository" / "pipeline" / "global"
    shutil.copytree(ROOT, copy, ignore=shutil.ignore_patterns("tests", "paths.yaml", "__pycache__"))
    settings = copy / "workflow_config.yaml"
    text = settings.read_text(encoding="utf-8")
    for name, day in DATES.items():
        text, count = re.subn(rf"(?m)^  {name}: \S+$", f"  {name}: {day}", text)
        assert count == 1, name
    settings.write_text(text, encoding="utf-8")
    return copy


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript is not installed")
def test_the_5_km_index_of_a_new_site(workflow, tmp_path, name_paths_file):
    name_paths_file(
        scratch_root=str(tmp_path / "work"),
        result_root=str(tmp_path / "results"),
        figure_root=str(tmp_path / "figures"),
    )

    def run(*command: str) -> str:
        result = subprocess.run(
            [sys.executable, str(workflow / command[0]), *command[1:]],
            capture_output=True,
            text=True,
            env=os.environ,
        )
        assert result.returncode == 0, result.stdout + result.stderr
        return result.stdout

    run(
        "step1.1_prepare_site_table.py", "--site-id", SITE_ID, "--lat", "-30.27",
        "--lon", "149.80", "--without-landsat",
    )
    site = get_site(workflow / "config" / "sites.csv", SITE_ID)
    write_downloads(tmp_path / "work", site)
    output = run("run_site.py", "--site-id", SITE_ID, "--stage", "prepare", "fill", "index", "audit")
    assert "[6/6] audit" in output

    folder = tmp_path / "work" / "indices" / "moderate" / "modis" / SITE_ID / "smadi_log" / "2020"
    computed = [
        day
        for day in days_between(DATES["analysis_start"], DATES["analysis_end"])
        if observed("smap", day) and observed("modis_lst", day) and observed("modis_ndvi", day + LAG)
    ]
    assert sorted(path.stem[-8:] for path in folder.glob("*.tif")) == [
        f"{day:%Y%m%d}" for day in computed
    ]
    for day in (date(2020, 1, 1), date(2020, 3, 4), GAP_DAY, date(2020, 12, 2)):
        with rasterio.open(folder / f"smadi_log_moderate_{SITE_ID}_{day:%Y%m%d}.tif") as dataset:
            assert dataset.bounds == site.bounds
            np.testing.assert_allclose(dataset.read(1), expected_index(day), atol=2e-3)

    with (tmp_path / "results" / f"audit_moderate_modis_{SITE_ID}.csv").open() as handle:
        assert [row["status"] for row in csv.DictReader(handle)] == ["passed"]
    provenance = (tmp_path / "results" / f"provenance_moderate_modis_{SITE_ID}.txt").read_text()
    assert f"sites={SITE_ID}\n" in provenance and "ubestarfm" not in provenance
