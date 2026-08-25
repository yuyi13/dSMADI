#!/usr/bin/env python3
"""
Script: test_gapfill_fusion.py
Objective: Verify SG center filling, temporal windows, raster discovery, blockwise outputs, and gap-fill inventories.
Author: Yi Yu, OpenAI Codex
Created: 2026-06-22
Last updated: 2026-08-25
Inputs: Synthetic temporal arrays and raster series.
Outputs: Pytest assertions.
Usage: pytest -q /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/tests/test_gapfill_fusion.py
Dependencies: pytest, numpy, rasterio
"""

from datetime import date, timedelta
import csv
import importlib.util
from pathlib import Path
import sys

import numpy as np
import pytest
import rasterio
from rasterio.transform import from_origin
import yaml

from fusion_common import (
    SeriesRecord,
    daily_center_windows,
    discover_landsat_records,
    discover_moderate_records,
    gapfill_center_raster,
    landsat_calendar_center_windows,
    landsat_center_windows,
    sg_fill_center,
)
from global_common import Site


ROOT = Path(__file__).resolve().parents[1]


def load_gapfill_module():
    spec = importlib.util.spec_from_file_location(
        "gapfill_fusion_inputs",
        ROOT / "06_gapfill_fusion_inputs.py",
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["gapfill_fusion_inputs"] = module
    spec.loader.exec_module(module)
    return module


def quadratic(x):
    return 0.5 * x**2 - 2.0 * x + 7.0


def test_sg_reconstructs_missing_quadratic_center():
    offsets = np.arange(-8, 9, dtype=np.float64)
    values = quadratic(offsets)[:, None, None]
    values[8, 0, 0] = np.nan
    result, filled = sg_fill_center(
        values,
        offsets,
        center_index=8,
        min_valid=5,
        value_range=(-100, 100),
    )
    assert result[0, 0] == 7.0
    assert filled[0, 0]


def test_sg_never_changes_observed_center():
    offsets = np.arange(-8, 9, dtype=np.float64)
    values = quadratic(offsets)[:, None, None]
    values[8, 0, 0] = np.float64(7.125)
    result, filled = sg_fill_center(
        values,
        offsets,
        center_index=8,
        min_valid=5,
        value_range=(-100, 100),
    )
    assert result[0, 0] == np.float64(7.125)
    assert not filled[0, 0]


def test_sg_requires_minimum_count_and_both_sides():
    offsets = np.arange(-8, 9, dtype=np.float64)
    values = np.full((17, 1, 2), np.nan)
    values[[0, 1, 2, 15], 0, 0] = quadratic(
        offsets[[0, 1, 2, 15]]
    )
    values[[0, 1, 2, 3, 4], 0, 1] = quadratic(
        offsets[[0, 1, 2, 3, 4]]
    )
    result, filled = sg_fill_center(
        values,
        offsets,
        center_index=8,
        min_valid=5,
        value_range=(-100, 100),
    )
    assert np.isnan(result).all()
    assert not filled.any()


def test_landsat_uses_actual_elapsed_days():
    offsets = np.array([-40.0, -8.0, 0.0, 24.0, 56.0])
    values = quadratic(offsets)[:, None, None]
    values[2, 0, 0] = np.nan
    result, filled = sg_fill_center(
        values,
        offsets,
        center_index=2,
        min_valid=3,
        value_range=(-5000, 5000),
    )
    assert result[0, 0] == 7.0
    assert filled[0, 0]


def test_sg_rejects_out_of_range_estimate():
    offsets = np.arange(-2, 3, dtype=np.float64)
    values = np.full((5, 1, 1), 2.0)
    values[2, 0, 0] = np.nan
    result, filled = sg_fill_center(
        values,
        offsets,
        center_index=2,
        min_valid=3,
        value_range=(-1, 1),
    )
    assert np.isnan(result[0, 0])
    assert not filled[0, 0]


def test_sg_rejects_out_of_range_observed_center_before_filling():
    offsets = np.arange(-2, 3, dtype=np.float64)
    values = (300.0 + offsets**2)[:, None, None]
    values[2, 0, 0] = 149.0
    result, filled = sg_fill_center(
        values,
        offsets,
        center_index=2,
        min_valid=3,
        value_range=(250.0, 350.0),
    )
    assert result[0, 0] == 300.0
    assert filled[0, 0]


def record(day, scene_id=""):
    return SeriesRecord(
        date=day,
        path=Path(f"/tmp/{day:%Y%m%d}_{scene_id}.tif"),
        scene_id=scene_id,
        band_index=1,
    )


def test_daily_windows_require_all_17_calendar_dates():
    start = date(2020, 1, 1)
    records = [
        record(start + timedelta(days=index))
        for index in range(17)
    ]
    windows = daily_center_windows(records, half_window=8)
    assert len(windows) == 1
    assert windows[0].center.date == date(2020, 1, 9)
    assert windows[0].offsets.tolist() == list(range(-8, 9))
    assert daily_center_windows(records[:-1], half_window=8) == []


def test_landsat_windows_use_order_but_elapsed_day_offsets():
    days = [
        date(2020, 1, 1),
        date(2020, 1, 9),
        date(2020, 2, 10),
        date(2020, 2, 26),
        date(2020, 4, 1),
    ]
    records = [
        record(day, f"S{index}")
        for index, day in enumerate(days)
    ]
    windows = landsat_center_windows(records, half_window=2)
    assert len(windows) == 1
    assert windows[0].center.scene_id == "S2"
    assert windows[0].offsets.tolist() == [
        -40.0,
        -32.0,
        0.0,
        16.0,
        51.0,
    ]


def test_landsat_windows_reject_duplicate_acquisition_dates():
    day = date(2020, 1, 1)
    records = [record(day, "SCENE_A"), record(day, "SCENE_B")]
    with pytest.raises(ValueError, match="duplicate acquisition dates"):
        landsat_center_windows(records, half_window=1)


def test_landsat_calendar_windows_use_variable_scene_counts():
    days = [
        date(2020, 1, 1),
        date(2020, 1, 20),
        date(2020, 2, 1),
        date(2020, 2, 15),
        date(2020, 3, 1),
        date(2020, 3, 15),
        date(2020, 4, 1),
    ]
    records = [
        record(day, f"S{index}")
        for index, day in enumerate(days)
    ]
    windows = landsat_calendar_center_windows(
        records,
        half_window_days=45,
        minimum_observations=3,
    )
    assert [window.center.scene_id for window in windows] == ["S3"]
    assert windows[0].center_index == 3
    assert windows[0].offsets.tolist() == [
        -45.0,
        -26.0,
        -14.0,
        0.0,
        15.0,
        29.0,
    ]


def test_landsat_calendar_windows_require_three_observations():
    records = [
        record(date(2020, 1, 1), "S0"),
        record(date(2020, 2, 15), "S1"),
        record(date(2020, 4, 1), "S2"),
    ]
    assert landsat_calendar_center_windows(
        records,
        half_window_days=45,
        minimum_observations=3,
    ) == []


def test_discover_moderate_records_parses_dates(tmp_path):
    root = tmp_path / "raw"
    root.mkdir()
    for day in ("20200101", "20200102"):
        (
            root / f"modis_ndvi_US-Mo3_{day}_0p001.tif"
        ).touch()
    records = discover_moderate_records(
        root,
        "modis_ndvi",
        "US-Mo3",
    )
    assert [item.date.isoformat() for item in records] == [
        "2020-01-01",
        "2020-01-02",
    ]
    assert all(item.band_index == 1 for item in records)


def test_discover_native_5km_records_and_band_index(tmp_path):
    root = tmp_path / "raw"
    root.mkdir()
    path = root / "modis_lst_US-Mo3_20200101_0p05.tif"
    path.touch()
    records = discover_moderate_records(
        root,
        "modis_lst",
        "US-Mo3",
        resolution=0.05,
        band_index=1,
    )
    assert len(records) == 1
    assert records[0].path == path
    assert records[0].band_index == 1


def test_discover_landsat_records_parses_scene_ids(tmp_path):
    root = tmp_path / "landsat"
    root.mkdir()
    names = [
        (
            "lst_US-Mo3_2020-01-01_"
            "1_LC08_025033_20200101_0p001.tif"
        ),
        (
            "lst_US-Mo3_2020-01-09_"
            "2_LC09_025033_20200109_0p001.tif"
        ),
    ]
    for name in names:
        (root / name).touch()
    records = discover_landsat_records(
        root,
        "lst",
        "US-Mo3",
        25,
        33,
    )
    assert [(item.date.isoformat(), item.scene_id) for item in records] == [
        ("2020-01-01", "1_LC08_025033_20200101"),
        ("2020-01-09", "2_LC09_025033_20200109"),
    ]


def make_daily_raster_series(tmp_path):
    offsets = np.arange(-8, 9, dtype=np.float64)
    records = []
    profile = {
        "driver": "GTiff",
        "width": 7,
        "height": 6,
        "count": 1,
        "dtype": "float32",
        "crs": "EPSG:4326",
        "transform": from_origin(0, 6, 1, 1),
        "nodata": np.nan,
    }
    start = date(2020, 1, 1)
    for index, offset in enumerate(offsets):
        values = np.full(
            (6, 7),
            quadratic(np.asarray(offset)),
            dtype=np.float32,
        )
        if index == 8:
            values[2, 3] = np.nan
        path = (
            tmp_path
            / f"daily_{start + timedelta(days=index):%Y%m%d}.tif"
        )
        with rasterio.open(path, "w", **profile) as dataset:
            dataset.write(values, 1)
        records.append(
            SeriesRecord(
                date=start + timedelta(days=index),
                path=path,
                scene_id="",
                band_index=1,
            )
        )
    return records


def assert_rasters_equal(first_path, second_path):
    with rasterio.open(first_path) as first:
        first_values = first.read(1)
        first_profile = (first.crs, first.transform, first.shape)
    with rasterio.open(second_path) as second:
        second_values = second.read(1)
        second_profile = (second.crs, second.transform, second.shape)
    assert first_profile == second_profile
    np.testing.assert_allclose(
        first_values,
        second_values,
        equal_nan=True,
    )


def run_center_with_one_gap(tmp_path):
    records = make_daily_raster_series(tmp_path)
    return gapfill_center_raster(
        records=records,
        offsets=np.arange(-8, 9, dtype=float),
        center_index=8,
        output_path=tmp_path / "filled.tif",
        mask_path=tmp_path / "mask.tif",
        min_valid=5,
        value_range=(-100, 100),
        block_size=3,
        metadata={"processing_version": "test"},
        band_name="test_value",
    )


def test_blockwise_gapfill_matches_single_block(tmp_path):
    records = make_daily_raster_series(tmp_path)
    whole = gapfill_center_raster(
        records=records,
        offsets=np.arange(-8, 9, dtype=float),
        center_index=8,
        output_path=tmp_path / "whole.tif",
        mask_path=tmp_path / "whole_mask.tif",
        min_valid=5,
        value_range=(-100, 100),
        block_size=64,
        metadata={"processing_version": "test"},
        band_name="test_value",
    )
    blocked = gapfill_center_raster(
        records=records,
        offsets=np.arange(-8, 9, dtype=float),
        center_index=8,
        output_path=tmp_path / "blocked.tif",
        mask_path=tmp_path / "blocked_mask.tif",
        min_valid=5,
        value_range=(-100, 100),
        block_size=3,
        metadata={"processing_version": "test"},
        band_name="test_value",
    )
    assert_rasters_equal(whole.output_path, blocked.output_path)
    assert_rasters_equal(whole.mask_path, blocked.mask_path)


def test_raw_mask_marks_only_original_observations(tmp_path):
    result = run_center_with_one_gap(tmp_path)
    with rasterio.open(result.mask_path) as source:
        mask = source.read(1)
    with rasterio.open(result.output_path) as source:
        filled = source.read(1)
        assert source.descriptions == ("test_value",)
    assert mask[2, 3] == 0
    assert np.isfinite(filled[2, 3])
    assert result.filled_pixels == 1


def test_moderate_output_paths_are_separate(tmp_path):
    module = load_gapfill_module()
    paths = module.gapfill_output_paths(
        tmp_path,
        series="modis_ndvi",
        site_id="US-Mo3",
        day=date(2020, 1, 9),
    )
    assert paths.filled.name.endswith("_sg_0p001.tif")
    assert paths.mask.name.endswith("_raw_mask_0p001.tif")


def test_native_5km_output_paths_are_separate_from_fusion(tmp_path):
    module = load_gapfill_module()
    paths = module.gapfill_output_paths(
        tmp_path,
        series="modis_lst",
        site_id="US-Mo3",
        day=date(2020, 1, 9),
        target_resolution=0.05,
    )
    assert paths.filled.name.endswith("_sg_0p05.tif")
    assert paths.mask.name.endswith("_raw_mask_0p05.tif")
    assert (
        module.processing_version_for_series("modis_lst", 0.05)
        == module.MODIS_LST_SMADI_PROCESSING_VERSION
    )


def test_lst_versions_encode_sg31_and_sg3m_contracts():
    module = load_gapfill_module()
    assert (
        module.processing_version_for_series("modis_lst", 0.001)
        == module.MODIS_LST_FUSION_PROCESSING_VERSION
    )
    assert (
        module.processing_version_for_series("modis_lst", 0.05)
        == module.MODIS_LST_SMADI_PROCESSING_VERSION
    )
    assert (
        module.processing_version_for_series("landsat_lst", 0.001)
        == module.LANDSAT_LST_PROCESSING_VERSION
    )


def test_modis_ndvi_versions_record_all_processed_qa_policy():
    module = load_gapfill_module()
    assert (
        module.processing_version_for_series("modis_ndvi", 0.001)
        == module.MODIS_NDVI_FUSION_PROCESSING_VERSION
    )
    assert (
        module.processing_version_for_series("modis_ndvi", 0.05)
        == module.MODIS_NDVI_SMADI_PROCESSING_VERSION
    )
    assert "sg31_min5" in module.MODIS_NDVI_FUSION_PROCESSING_VERSION
    assert "sg31_min5" in module.MODIS_NDVI_SMADI_PROCESSING_VERSION
    assert (
        module.processing_version_for_series("landsat_ndvi", 0.001)
        == module.LANDSAT_NDVI_PROCESSING_VERSION
    )
    assert "sg3m_min3" in module.LANDSAT_NDVI_PROCESSING_VERSION


def test_viirs_ndvi_versions_record_all_processed_qa_policy():
    module = load_gapfill_module()
    assert (
        module.processing_version_for_series("viirs_ndvi", 0.001)
        == module.VIIRS_NDVI_FUSION_PROCESSING_VERSION
    )
    assert (
        module.processing_version_for_series("viirs_ndvi", 0.05)
        == module.VIIRS_NDVI_SMADI_PROCESSING_VERSION
    )


def test_daily_edges_are_copied_without_fill():
    module = load_gapfill_module()
    start = date(2020, 1, 1)
    records = [
        record(start + timedelta(days=index))
        for index in range(17)
    ]
    rows = module.plan_gapfill_rows(
        records=records,
        series_kind="daily",
        start=date(2020, 1, 1),
        end=date(2020, 1, 17),
        half_window=8,
    )
    assert rows[0].status == "edge_copied"
    assert rows[7].status == "edge_copied"
    assert rows[8].status == "fillable"
    assert rows[-1].status == "edge_copied"


def test_gapfill_cli_runs_complete_daily_fixture(tmp_path, monkeypatch):
    module = load_gapfill_module()
    site = Site(
        site_id="US-Mo3",
        site_name="Fixture",
        lat=0.002,
        lon=0.002,
        min_lon=0.0,
        min_lat=0.0,
        max_lon=0.004,
        max_lat=0.004,
    )
    raw_root = (
        tmp_path / "raw" / "gee" / "modis_ndvi" / site.site_id / "2020"
    )
    raw_root.mkdir(parents=True)
    profile = {
        "driver": "GTiff",
        "width": 4,
        "height": 4,
        "count": 1,
        "dtype": "float32",
        "crs": "EPSG:4326",
        "transform": from_origin(0.0, 0.004, 0.001, 0.001),
        "nodata": np.nan,
    }
    start = date(2020, 1, 1)
    for index in range(31):
        values = np.full(
            (4, 4),
            0.2 + 0.001 * (index - 15) ** 2,
            dtype=np.float32,
        )
        if index == 15:
            values[1, 2] = np.nan
        day = start + timedelta(days=index)
        path = (
            raw_root
            / f"modis_ndvi_{site.site_id}_{day:%Y%m%d}_0p001.tif"
        )
        with rasterio.open(path, "w", **profile) as output:
            output.write(values, 1)
            output.set_band_description(1, "MODIS_NDVI_NBAR")
    config = yaml.safe_load(
        (ROOT / "workflow_config.yaml").read_text(encoding="utf-8")
    )
    config["paths"]["scratch_root"] = str(tmp_path)
    config_path = tmp_path / "workflow_config.yaml"
    config_path.write_text(
        yaml.safe_dump(config, sort_keys=False),
        encoding="utf-8",
    )
    monkeypatch.setattr(module, "CONFIG_PATH", config_path)
    monkeypatch.setattr(module, "get_site", lambda path, site_id: site)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "06_gapfill_fusion_inputs.py",
            "--site-id",
            site.site_id,
            "--series",
            "modis_ndvi",
            "--start-date",
            "2020-01-01",
            "--end-date",
            "2020-01-31",
            "--block-size",
            "2",
        ],
    )
    assert module.main() == 0
    output_root = (
        tmp_path
        / "prepared"
        / "fusion_inputs"
        / "moderate"
        / "modis_ndvi"
        / site.site_id
        / "2020"
    )
    assert len(list(output_root.glob("*_sg_0p001.tif"))) == 31
    assert len(list(output_root.glob("*_raw_mask_0p001.tif"))) == 31
    center = (
        output_root
        / f"modis_ndvi_{site.site_id}_20200116_sg_0p001.tif"
    )
    center_mask = (
        output_root
        / f"modis_ndvi_{site.site_id}_20200116_raw_mask_0p001.tif"
    )
    with rasterio.open(center) as source:
        assert source.read(1)[1, 2] == np.float32(0.2)
    with rasterio.open(center_mask) as source:
        assert source.read(1)[1, 2] == 0
    inventory_path = (
        tmp_path
        / "inventory"
        / "gapfill"
        / "modis_ndvi_US-Mo3_20200101_20200131.csv"
    )
    with inventory_path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 31
    assert rows[15]["status"] == "gap_filled"
