#!/usr/bin/env python3
"""
Script: test_download_viirs_ndvi.py
Objective: Test the date, grid, file name, raster check and resampling functions of the VIIRS downloader (step 6.1).
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-20
Last updated: Unknown
Inputs: Temporary GeoTIFFs and scripts/analysis/step6.1_download_viirs_ndvi.py.
Outputs: Pytest pass or failure status.
Usage: python -m pytest scripts/analysis/tests/test_download_viirs_ndvi.py
Dependencies: pytest, rasterio, numpy, earthengine-api, requests
"""

import importlib.util
from datetime import date
from pathlib import Path

import numpy as np
import rasterio
from rasterio.transform import Affine


# Load the downloader as a module from the folder above this test.
SCRIPT = Path(__file__).resolve().parents[1] / "step6.1_download_viirs_ndvi.py"
SPEC = importlib.util.spec_from_file_location("viirs_downloader", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


# Days of the first, a complete and the last year.
def test_dates_for_partial_and_complete_years():
    assert MODULE.dates_for_year(2015)[0] == date(2015, 8, 1)
    assert MODULE.dates_for_year(2015)[-1] == date(2015, 12, 31)
    assert len(MODULE.dates_for_year(2016)) == 366
    assert MODULE.dates_for_year(2024)[-1] == date(2024, 3, 31)


# Grid of the final product.
def test_target_transform_uses_authoritative_bounds():
    site = {"xmn": "146", "xmx": "147", "ymn": "-35.3", "ymx": "-34.3"}
    assert MODULE.target_transform(site) == Affine(
        0.001,
        0,
        146,
        0,
        -0.001,
        -34.3,
    )


# Grid of the download.
def test_intermediate_transform_uses_point_zero_zero_five_degree_grid():
    site = {"xmn": "146", "xmx": "147", "ymn": "-35.3", "ymx": "-34.3"}
    assert MODULE.intermediate_transform(site) == Affine(
        0.005,
        0,
        146,
        0,
        -0.005,
        -34.3,
    )


# The request asks for the download grid only.
def test_download_parameters_request_only_the_intermediate_grid():
    site = {"xmn": "146", "xmx": "147", "ymn": "-35.3", "ymx": "-34.3"}
    parameters = MODULE.intermediate_download_parameters(
        site,
        date(2023, 1, 2),
    )
    assert parameters["crs"] == "EPSG:4326"
    assert parameters["crs_transform"] == [
        0.005,
        0.0,
        146.0,
        0.0,
        -0.005,
        -34.3,
    ]
    assert parameters["dimensions"] == [200, 200]


# File naming.
def test_output_path_matches_project_naming(tmp_path):
    output = MODULE.output_path(tmp_path, "Yanco", date(2023, 1, 2))
    assert output == (
        tmp_path / "Yanco" / "VNP43IA4_NDVI_NBAR_20230102.tif"
    )


# A correct file passes, including an NDVI of zero.
def test_validate_raster_accepts_exact_grid_and_zero_ndvi(tmp_path):
    path = tmp_path / "valid.tif"
    transform = Affine(0.001, 0, 146, 0, -0.001, -34.3)
    profile = {
        "driver": "GTiff",
        "width": 1000,
        "height": 1000,
        "count": 1,
        "dtype": "float32",
        "crs": "EPSG:4326",
        "transform": transform,
        "nodata": np.nan,
    }
    with rasterio.open(path, "w", **profile) as dst:
        dst.write(np.zeros((1, 1000, 1000), dtype=np.float32))
        dst.update_tags(processing_version=MODULE.PROCESSING_VERSION)

    site = {"xmn": "146", "xmx": "147", "ymn": "-35.3", "ymx": "-34.3"}
    valid, reason = MODULE.validate_raster(path, site)
    assert valid is True
    assert reason == "ok"


# A file from another processing method fails.
def test_validate_raster_rejects_old_direct_reprojection(tmp_path):
    path = tmp_path / "old_direct_export.tif"
    profile = {
        "driver": "GTiff",
        "width": 1000,
        "height": 1000,
        "count": 1,
        "dtype": "float32",
        "crs": "EPSG:4326",
        "transform": Affine(0.001, 0, 146, 0, -0.001, -34.3),
        "nodata": np.nan,
    }
    with rasterio.open(path, "w", **profile) as dst:
        dst.write(np.zeros((1, 1000, 1000), dtype=np.float32))

    site = {"xmn": "146", "xmx": "147", "ymn": "-35.3", "ymx": "-34.3"}
    valid, reason = MODULE.validate_raster(path, site)
    assert valid is False
    assert reason.startswith("processing_version=")


# Nearest-neighbour resampling repeats each coarse cell.
def test_resample_to_final_repeats_intermediate_cells_by_nearest(tmp_path):
    intermediate = tmp_path / "intermediate.tif"
    final = tmp_path / "final.tif"
    site = {"xmn": "146", "xmx": "147", "ymn": "-35.3", "ymx": "-34.3"}
    source = np.arange(200 * 200, dtype=np.float32).reshape(200, 200)
    profile = {
        "driver": "GTiff",
        "width": 200,
        "height": 200,
        "count": 1,
        "dtype": "float32",
        "crs": "EPSG:4326",
        "transform": Affine(0.005, 0, 146, 0, -0.005, -34.3),
        "nodata": np.nan,
    }
    with rasterio.open(intermediate, "w", **profile) as dst:
        dst.write(source, 1)

    MODULE.resample_to_final(intermediate, final, site)

    with rasterio.open(final) as dataset:
        result = dataset.read(1)
        assert dataset.transform == MODULE.target_transform(site)
        assert dataset.width == 1000
        assert dataset.height == 1000
        assert dataset.tags()["processing_version"] == MODULE.PROCESSING_VERSION
        assert np.all(result[0:5, 0:5] == source[0, 0])
        assert np.all(result[5:10, 5:10] == source[1, 1])
