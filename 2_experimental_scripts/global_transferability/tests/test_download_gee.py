#!/usr/bin/env python3
"""
Script: test_download_gee.py
Objective: Verify exact intermediate grids, local resampling, Landsat tiling, and output naming.
Author: Yi Yu, OpenAI Codex
Created: 2026-06-20
Last updated: 2026-08-25
Inputs: Temporary rasters and deterministic site definitions.
Outputs: Pytest pass or failure status.
Usage: pytest -q /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/tests/test_download_gee.py
Dependencies: pytest, numpy, rasterio, pyproj
"""

from datetime import date
import importlib.util
from pathlib import Path
import sys

import numpy as np
import pytest
import rasterio
from rasterio.transform import Affine

from gee_products import intermediate_parameters
from global_common import GridSpec, validate_raster


SCRIPT = Path(__file__).resolve().parents[1] / "01_download_gee.py"
SPEC = importlib.util.spec_from_file_location("download_gee", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def load_landsat_module():
    script = Path(__file__).resolve().parents[1] / "05_prepare_landsat.py"
    spec = importlib.util.spec_from_file_location(
        "prepare_landsat",
        script,
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["prepare_landsat"] = module
    spec.loader.exec_module(module)
    return module


def create_test_raster(
    path: Path,
    site,
    resolution: float,
    value: float,
) -> Path:
    grid = GridSpec.for_site(site, resolution)
    profile = {
        "driver": "GTiff",
        "width": grid.width,
        "height": grid.height,
        "count": 1,
        "dtype": "float32",
        "crs": grid.crs,
        "transform": grid.transform,
        "nodata": np.nan,
    }
    with rasterio.open(path, "w", **profile) as dataset:
        dataset.write(
            np.full(grid.shape, value, dtype=np.float32),
            1,
        )
        dataset.set_band_description(1, "sm_surface")
    return path


def test_modis_ndvi_intermediate_is_200_square(site):
    params = intermediate_parameters(
        "modis_ndvi",
        site,
        date(2020, 1, 1),
    )
    assert params["dimensions"] == [200, 200]
    assert params["crs_transform"] == [
        0.005,
        0.0,
        site.min_lon,
        0.0,
        -0.005,
        site.max_lat,
    ]


def test_product_output_paths_are_separate_by_grid(site, tmp_path):
    paths = MODULE.moderate_output_paths(
        tmp_path,
        "modis_ndvi",
        site,
        date(2020, 1, 2),
    )
    assert paths.intermediate.name == (
        "modis_ndvi_TEST_20200102_intermediate_0p005.tif"
    )
    assert paths.moderate.name == "modis_ndvi_TEST_20200102_0p05.tif"
    assert paths.fusion.name == "modis_ndvi_TEST_20200102_0p001.tif"


def test_landsat_request_is_split_below_safety_limit(site):
    grid = MODULE.landsat_native_grid(site)
    windows = MODULE.tile_windows(
        grid,
        band_count=4,
        bytes_per_sample=4,
        max_bytes=24 * 1024 * 1024,
        max_dimension=10000,
    )
    assert len(windows) > 1
    assert all(
        MODULE.estimated_window_bytes(window, 4, 4)
        <= 24 * 1024 * 1024
        for window in windows
    )
    assert sum(window.width * window.height for window in windows) == (
        grid.width * grid.height
    )


def test_smap_second_stage_uses_bilinear_and_exact_grid(
    site,
    tmp_path,
):
    source = create_test_raster(
        tmp_path / "source.tif",
        site,
        resolution=0.1,
        value=0.25,
    )
    output = tmp_path / "smap_0p001.tif"
    MODULE.resample_intermediate(
        source_path=source,
        output_path=output,
        target_grid=GridSpec.for_site(site, 0.001),
        band_names=["sm_surface"],
        resampling_by_band={"sm_surface": "bilinear"},
        processing_version="test-version",
        metadata={"source_collection": "NASA/SMAP/SPL4SMGP/008"},
    )
    assert validate_raster(
        output,
        GridSpec.for_site(site, 0.001),
        ["sm_surface"],
        "float32",
        "test-version",
        (0, 0.9),
    ) == (True, "ok")
    with rasterio.open(output) as dataset:
        assert dataset.tags()["source_collection"] == (
            "NASA/SMAP/SPL4SMGP/008"
        )
        assert np.nanmean(dataset.read(1)) == np.float32(0.25)


def test_tile_transform_matches_parent_grid(site):
    grid = MODULE.landsat_native_grid(site)
    window = MODULE.tile_windows(
        grid,
        band_count=4,
        bytes_per_sample=4,
        max_bytes=24 * 1024 * 1024,
        max_dimension=10000,
    )[0]
    transform = MODULE.window_transform(grid, window)
    assert transform.a == 30
    assert transform.e == -30
    assert transform.c >= grid.transform.c
    assert transform.f <= grid.transform.f


def test_landsat_derivation_scales_and_masks_qa():
    module = load_landsat_module()
    red_dn = np.array([[10000.0, 10000.0], [7272.7273, 10000.0]])
    nir_dn = np.array([[20000.0, 20000.0], [7272.7273, 15000.0]])
    st_dn = np.array([[45000.0, 45000.0], [45000.0, np.nan]])
    qa = np.array([[0, 1], [0, 0]], dtype=np.uint16)
    ndvi, lst = module.derive_landsat_arrays(
        red_dn,
        nir_dn,
        st_dn,
        qa,
    )
    red = red_dn[0, 0] * 0.0000275 - 0.2
    nir = nir_dn[0, 0] * 0.0000275 - 0.2
    assert ndvi[0, 0] == pytest.approx((nir - red) / (nir + red))
    assert np.isnan(ndvi[0, 1])
    assert ndvi[1, 0] == pytest.approx(0.0)
    assert lst[0, 0] == pytest.approx(45000 * 0.00341802 + 149.0)
    assert np.isnan(lst[0, 1])
    assert np.isnan(lst[1, 1])


def test_landsat_derivation_masks_zero_fill_and_nonphysical_lst():
    module = load_landsat_module()
    red_dn = np.array([[0.0, 10000.0, 10000.0]])
    nir_dn = np.array([[20000.0, 0.0, 20000.0]])
    st_dn = np.array([[0.0, 1.0, 45000.0]])
    qa = np.zeros((1, 3), dtype=np.uint16)
    ndvi, lst = module.derive_landsat_arrays(
        red_dn,
        nir_dn,
        st_dn,
        qa,
    )
    assert np.isnan(ndvi[0, 0])
    assert np.isnan(ndvi[0, 1])
    assert np.isfinite(ndvi[0, 2])
    assert np.isnan(lst[0, 0])
    assert np.isnan(lst[0, 1])
    assert lst[0, 2] == pytest.approx(302.8109)
    assert not np.any(lst == 149.0)


def test_target_wrs_selection_excludes_adjacent_scenes():
    module = load_landsat_module()
    rows = [
        {
            "date": "2020-01-01",
            "scene_id": "1_LC08_024033_20200101",
        },
        {
            "date": "2020-01-02",
            "scene_id": "1_LC08_025033_20200102",
        },
        {
            "date": "2020-01-03",
            "scene_id": "2_LC09_025033_20200103",
        },
    ]
    selected = module.select_target_wrs_rows(rows, 25, 33)
    assert [row["scene_id"] for row in selected] == [
        "1_LC08_025033_20200102",
        "2_LC09_025033_20200103",
    ]


def test_landsat_alignment_uses_exact_fusion_grid(tmp_path, site):
    module = load_landsat_module()
    source = tmp_path / "native.tif"
    output = tmp_path / "aligned.tif"
    with rasterio.open(
        source,
        "w",
        driver="GTiff",
        width=2,
        height=2,
        count=1,
        dtype="float32",
        crs="EPSG:4326",
        transform=Affine(
            0.5,
            0,
            site.min_lon,
            0,
            -0.5,
            site.max_lat,
        ),
        nodata=np.nan,
    ) as dataset:
        dataset.write(np.ones((2, 2), dtype=np.float32), 1)
    module.align_continuous_raster(
        source,
        output,
        site,
        "ndvi",
        "1_LC08_025033_20200101",
        "2020-01-01",
        25,
        33,
    )
    with rasterio.open(output) as dataset:
        assert dataset.crs.to_string() == "EPSG:4326"
        assert (dataset.height, dataset.width) == (1000, 1000)
        assert dataset.transform == Affine(
            0.001,
            0,
            site.min_lon,
            0,
            -0.001,
            site.max_lat,
        )
        assert dataset.tags()["wrs_path"] == "025"
        assert dataset.tags()["wrs_row"] == "033"
