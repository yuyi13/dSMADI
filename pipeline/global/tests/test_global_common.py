#!/usr/bin/env python3
"""
Script: test_global_common.py
Objective: Check the shared dates, the site table, grids, solar times, raster validation, and output audits.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-06-20
Last updated: 2026-12-25
Inputs: Site table, workflow_config.yaml, and temporary rasters.
Outputs: Test results of pytest.
Usage: python -m pytest pipeline/global/tests/test_global_common.py
Dependencies: pytest and the packages of steps 2.1 and 7.1
"""

from datetime import date, datetime, timezone
import hashlib
import importlib.util
import os
from pathlib import Path
import sys

import numpy as np
import pytest
import rasterio
from rasterio.transform import Affine, from_origin

from global_common import (
    ANALYSIS_END,
    ANALYSIS_START,
    DOWNLOAD_END,
    DOWNLOAD_START,
    GridSpec,
    atomic_write_csv,
    block_label,
    dates_for_year,
    get_site,
    landsat_scene_matches_wrs,
    landsat_wrs_from_scene_id,
    load_config,
    load_sites,
    local_solar_target_utc,
    read_site_rows,
    recorded_landsat_scenes,
    requested_blocks,
    requested_period,
    select_sites,
    site_from_row,
    step_path,
    target_landsat_wrs,
    validate_raster,
)


ROOT = Path(__file__).resolve().parents[1]
SITE_TABLE = ROOT / "config" / "sites.csv"


def load_output_audit():
    script = ROOT / "step7.1_audit_outputs.py"
    spec = importlib.util.spec_from_file_location("audit_outputs", script)
    module = importlib.util.module_from_spec(spec)
    sys.modules["audit_outputs"] = module
    spec.loader.exec_module(module)
    return module


def load_raw_audit():
    script = ROOT / "step2.1_audit_raw_data.py"
    spec = importlib.util.spec_from_file_location("audit_raw", script)
    module = importlib.util.module_from_spec(spec)
    sys.modules["audit_raw"] = module
    spec.loader.exec_module(module)
    return module


def test_configured_date_ranges():
    assert DOWNLOAD_START == date(2015, 8, 1)
    assert DOWNLOAD_END == date(2024, 3, 31)
    assert ANALYSIS_START == date(2016, 1, 1)
    assert ANALYSIS_END == date(2023, 12, 31)
    assert dates_for_year(2015)[0] == DOWNLOAD_START
    assert dates_for_year(2016)[-1] == date(2016, 12, 31)
    assert dates_for_year(2024)[-1] == DOWNLOAD_END
    assert dates_for_year(2014) == []


def test_dates_of_a_step_follow_the_options():
    assert requested_period() == (DOWNLOAD_START, DOWNLOAD_END)
    assert requested_period(year=2015) == (DOWNLOAD_START, date(2015, 12, 31))
    assert requested_period(start=date(2020, 2, 1)) == (date(2020, 2, 1), DOWNLOAD_END)
    with pytest.raises(ValueError, match="outside the download period"):
        requested_period(year=2014)
    with pytest.raises(ValueError, match="cannot be combined"):
        requested_period(year=2020, end=date(2020, 2, 1))
    with pytest.raises(ValueError, match="must not follow"):
        requested_period(start=date(2020, 2, 1), end=date(2020, 1, 1))


def test_downloads_are_split_into_years_with_a_name_each():
    blocks = requested_blocks()
    assert len(blocks) == 10
    assert blocks[0] == (DOWNLOAD_START, date(2015, 12, 31))
    assert blocks[-1] == (date(2024, 1, 1), DOWNLOAD_END)
    assert [block_label(*block) for block in blocks] == [
        str(year) for year in range(2015, 2025)
    ]
    assert block_label(date(2020, 1, 1), date(2020, 1, 31)) == "20200101_20200131"


def test_site_table_holds_the_sites_of_the_paper():
    sites = {site.site_id: site for site in load_sites(SITE_TABLE)}
    assert {"CH-Oe2", "US-Mo3", "CN-Dmn"} <= set(sites)
    assert sites["CH-Oe2"].bounds == (7.2, 46.8, 8.2, 47.8)
    assert sites["US-Mo3"].bounds == (-92.6, 38.7, -91.6, 39.7)
    assert sites["CN-Dmn"].bounds == (99.9, 38.4, 100.9, 39.4)
    assert target_landsat_wrs(sites["CH-Oe2"]) == (195, 27)
    assert target_landsat_wrs(sites["US-Mo3"]) == (25, 33)
    assert target_landsat_wrs(sites["CN-Dmn"]) == (133, 33)
    assert [
        sites[site_id].utc_offset_hours for site_id in ("CH-Oe2", "US-Mo3", "CN-Dmn")
    ] == [1.0, -6.0, 8.0]


def site_row(**changes: str) -> dict[str, str]:
    """Return the first row of the site table with some cells replaced."""
    return read_site_rows(SITE_TABLE)[0] | changes


def test_a_site_row_needs_its_box_but_no_landsat_or_offset():
    site = site_from_row(site_row(landsat_path="", landsat_row="", utc_offset_hours=""))
    assert (site.landsat_path, site.landsat_row, site.utc_offset_hours) == (None, None, None)
    with pytest.raises(ValueError, match="step 1.1 finds them"):
        target_landsat_wrs(site)
    with pytest.raises(ValueError, match="lacks max_lat in the site table; step 1.1"):
        site_from_row(site_row(max_lat=""))


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"site_id": "Site_1"}, "Invalid site ID"),
        ({"site_id": "Site-20200101"}, "Invalid site ID"),
        ({"max_lon": "8.3"}, "longitude span is not 1 degree"),
        ({"lat": "50"}, "latitude is outside its bounds"),
        ({"lat": "north"}, "invalid lat"),
        ({"landsat_path": "234"}, "invalid Landsat path and row"),
        ({"landsat_row": ""}, "both landsat_path and landsat_row"),
        ({"utc_offset_hours": "15"}, "invalid utc_offset_hours"),
    ],
)
def test_invalid_site_rows_are_rejected(changes, message):
    with pytest.raises(ValueError, match=message):
        site_from_row(site_row(**changes))


def test_a_step_takes_one_site_or_the_whole_table():
    config = load_config(ROOT / "workflow_config.yaml")
    assert [site.site_id for site in select_sites(config, "US-Mo3")] == ["US-Mo3"]
    assert len(select_sites(config, None)) == len(load_sites(SITE_TABLE))
    with pytest.raises(ValueError, match="Unknown site ID: XX-Abc.*step 1.1 adds a site"):
        get_site(SITE_TABLE, "XX-Abc")


def test_steps_for_towers_and_100_m_leave_out_sites_without_their_columns(tmp_path):
    table = tmp_path / "sites.csv"
    rows = read_site_rows(SITE_TABLE)
    rows.append(
        site_row(site_id="Plain", landsat_path="", landsat_row="", utc_offset_hours="")
    )
    atomic_write_csv(rows, table, list(rows[0]))
    config = {"paths": {"site_table": str(table)}}
    names = [site.site_id for site in select_sites(config, None)]
    assert names[-1] == "Plain"
    for column in ("landsat_path", "utc_offset_hours"):
        assert [site.site_id for site in select_sites(config, None, column)] == names[:-1]
    atomic_write_csv(rows[-1:], table, list(rows[0]))
    with pytest.raises(ValueError, match="No site of the site table has a value for landsat_path"):
        select_sites(config, None, "landsat_path")


def test_scene_counts_are_on_record_for_the_paper_only(monkeypatch):
    config = load_config(ROOT / "workflow_config.yaml")
    assert recorded_landsat_scenes(config, "US-Mo3") == 206
    assert recorded_landsat_scenes(config, "Narrabri") is None
    monkeypatch.setattr("global_common.DOWNLOAD_END", date(2025, 3, 31))
    assert recorded_landsat_scenes(config, "US-Mo3") is None


def test_landsat_scene_ids_carry_the_path_and_row():
    scene_id = "2_LC09_025033_20230602"
    assert landsat_wrs_from_scene_id(scene_id) == (25, 33)
    assert landsat_scene_matches_wrs(scene_id, 25, 33)
    assert not landsat_scene_matches_wrs(scene_id, 24, 33)


def test_a_missing_path_of_one_step_is_named_when_the_step_needs_it():
    config = load_config(ROOT / "workflow_config.yaml")
    with pytest.raises(ValueError, match="This step needs the entry paths.emissivity_root"):
        step_path(config, "emissivity_root")
    # The archives have a default folder, so that both workflows meet without a setting.
    assert Path(config["paths"]["fluxnet_root"]) == (
        ROOT.parent / "fluxnet" / "outputs" / "archives"
    )


def test_exact_one_degree_grids():
    site = load_sites(SITE_TABLE)[0]
    assert GridSpec.for_site(site, 0.005).shape == (200, 200)
    assert GridSpec.for_site(site, 0.01).shape == (100, 100)
    assert GridSpec.for_site(site, 0.05).shape == (20, 20)
    assert GridSpec.for_site(site, 0.1).shape == (10, 10)
    assert GridSpec.for_site(site, 0.001).shape == (1000, 1000)
    assert GridSpec.for_site(site, 0.001).transform == Affine(
        0.001,
        0.0,
        site.min_lon,
        0.0,
        -0.001,
        site.max_lat,
    )


def test_local_solar_target_handles_longitude_offset():
    target = local_solar_target_utc(date(2020, 1, 1), 100.37223)
    assert target == datetime(
        2020,
        1,
        1,
        3,
        18,
        30,
        664800,
        tzinfo=timezone.utc,
    )


def test_atomic_csv_replaces_destination(tmp_path):
    destination = tmp_path / "inventory.csv"
    atomic_write_csv(
        [{"site_id": "CH-Oe2", "status": "downloaded"}],
        destination,
        ["site_id", "status"],
    )
    assert destination.read_text(encoding="utf-8").splitlines() == [
        "site_id,status",
        "CH-Oe2,downloaded",
    ]
    assert not destination.with_suffix(".csv.tmp").exists()


def test_validate_raster_accepts_zero_values_and_required_tags(
    tmp_path,
    site,
):
    path = tmp_path / "valid.tif"
    grid = GridSpec.for_site(site, 0.05)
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
        dataset.write(np.zeros(grid.shape, dtype=np.float32), 1)
        dataset.set_band_description(1, "MODIS_NDVI_NBAR")
        dataset.update_tags(processing_version="test-v1")

    assert validate_raster(
        path=path,
        grid=grid,
        bands=["MODIS_NDVI_NBAR"],
        dtype="float32",
        processing_version="test-v1",
        value_range=(-1.0, 1.0),
    ) == (True, "ok")


def test_validate_raster_rejects_wrong_processing_version(tmp_path, site):
    path = tmp_path / "invalid.tif"
    grid = GridSpec.for_site(site, 0.05)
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
        dataset.write(np.zeros(grid.shape, dtype=np.float32), 1)
        dataset.set_band_description(1, "MODIS_NDVI_NBAR")
        dataset.update_tags(processing_version="old")

    valid, reason = validate_raster(
        path=path,
        grid=grid,
        bands=["MODIS_NDVI_NBAR"],
        dtype="float32",
        processing_version="test-v1",
        value_range=(-1.0, 1.0),
    )
    assert valid is False
    assert reason == "processing_version=old"


def test_output_audit_rejects_duplicate_failed_and_missing_combinations():
    module = load_output_audit()
    rows = [
        {
            "site_id": "CH-Oe2",
            "ndvi_source": "modis",
            "scale": "moderate",
            "date": "2020-01-01",
            "status": "computed",
        },
        {
            "site_id": "CH-Oe2",
            "ndvi_source": "modis",
            "scale": "moderate",
            "date": "2020-01-01",
            "status": "failed",
        },
    ]
    errors = module.audit_inventory_rows(rows)
    assert "duplicate:CH-Oe2/modis/moderate/2020-01-01" in errors
    assert "failed:CH-Oe2/modis/moderate/2020-01-01" in errors
    missing = module.audit_required_combinations(
        rows[:1],
        ["CH-Oe2", "US-Mo3"],
        ["modis"],
        ["moderate", "highres"],
    )
    assert missing == [
        "missing_combination:CH-Oe2/modis/highres",
        "missing_combination:US-Mo3/modis/moderate",
        "missing_combination:US-Mo3/modis/highres",
    ]


def test_output_audit_prefers_newer_fusion_inventory(tmp_path):
    module = load_output_audit()
    newer_full = tmp_path / "a_full.csv"
    older_pilot = tmp_path / "z_pilot.csv"
    header = "target,ndvi_source,site_id,date,status,manifest_path\n"
    older_pilot.write_text(
        header + "ndvi,viirs,CH-Oe2,2016-11-21,fused,old.json\n",
        encoding="utf-8",
    )
    newer_full.write_text(
        header + "ndvi,viirs,CH-Oe2,2016-11-21,fused,new.json\n",
        encoding="utf-8",
    )
    os.utime(older_pilot, ns=(1_000_000_000, 1_000_000_000))
    os.utime(newer_full, ns=(2_000_000_000, 2_000_000_000))

    paths = sorted(
        [newer_full, older_pilot],
        key=module.inventory_recency_key,
    )
    rows = module.read_csv_rows(paths)
    selected = module.deduplicate_by_key(rows, module.fusion_key)

    assert len(selected) == 1
    assert selected[0]["manifest_path"] == "new.json"


def test_raw_audit_deduplicates_overlapping_restart_inventories(tmp_path):
    module = load_raw_audit()
    path = tmp_path / "scene.tif"
    path.write_bytes(b"valid")
    rows = [
        {
            "product": "landsat",
            "site_id": "US-Mo3",
            "date": "2023-06-01",
            "scene_id": "LC08_A",
            "native_path": str(path),
            "status": "downloaded",
            "processing_version": "landsat_c2_l2_v1",
        },
        {
            "product": "landsat",
            "site_id": "US-Mo3",
            "date": "2023-06-01",
            "scene_id": "LC08_A",
            "native_path": str(path),
            "status": "skipped_valid",
            "processing_version": "landsat_c2_l2_v1",
        },
    ]
    deduplicated, errors = module.deduplicate_inventory_rows(rows)
    assert errors == []
    assert len(deduplicated) == 1
    assert deduplicated[0]["status"] == "downloaded"
    assert module.audit_rows(deduplicated) == []


def test_raw_audit_reports_conflicting_overlaps(tmp_path):
    module = load_raw_audit()
    first = tmp_path / "first.tif"
    second = tmp_path / "second.tif"
    first.write_bytes(b"a")
    second.write_bytes(b"b")
    base = {
        "product": "landsat",
        "site_id": "US-Mo3",
        "date": "2023-06-01",
        "scene_id": "LC08_A",
        "status": "downloaded",
        "processing_version": "landsat_c2_l2_v1",
    }
    _, errors = module.deduplicate_inventory_rows(
        [
            base | {"native_path": str(first)},
            base | {"native_path": str(second)},
        ]
    )
    assert errors == [
        "conflicting_overlap:landsat/US-Mo3/2023-06-01/LC08_A:"
        "native_path"
    ]


def test_output_audit_requires_exact_index_dates():
    module = load_output_audit()
    rows = [
        {
            "site_id": "CH-Oe2",
            "ndvi_source": "modis",
            "scale": "moderate",
            "date": "2020-01-01",
            "status": "computed",
        },
        {
            "site_id": "CH-Oe2",
            "ndvi_source": "modis",
            "scale": "moderate",
            "date": "2020-01-03",
            "status": "missing_source",
        },
    ]
    assert module.audit_exact_index_dates(
        rows,
        ["CH-Oe2"],
        ["modis"],
        ["moderate"],
        date(2020, 1, 1),
        date(2020, 1, 3),
    ) == [
        "incomplete_dates:CH-Oe2/modis/moderate:1",
    ]


def test_gapfill_identity_includes_landsat_scene():
    module = load_output_audit()
    first = {
        "series": "landsat_lst",
        "site_id": "US-Mo3",
        "date": "2023-06-01",
        "scene_id": "LC08_A",
    }
    second = first | {"scene_id": "LC08_B"}
    assert module.gapfill_key(first) != module.gapfill_key(second)
    assert module.audit_expected_identities(
        [first],
        {module.gapfill_key(first), module.gapfill_key(second)},
        module.gapfill_key,
        "gapfill",
    ) == ["incomplete_gapfill:1"]


def test_output_audit_checks_exact_grids(tmp_path, site):
    module = load_output_audit()
    valid_path = tmp_path / "valid.tif"
    invalid_path = tmp_path / "invalid.tif"
    for path, resolution in (
        (valid_path, 0.05),
        (invalid_path, 0.1),
    ):
        grid = GridSpec.for_site(site, resolution)
        with rasterio.open(
            path,
            "w",
            driver="GTiff",
            width=grid.width,
            height=grid.height,
            count=1,
            dtype="float32",
            crs=grid.crs,
            transform=grid.transform,
            nodata=np.nan,
        ) as dataset:
            dataset.write(np.ones(grid.shape, dtype=np.float32), 1)
    assert module.validate_grid_file(valid_path, site, 0.05) == (
        True,
        "ok",
    )
    assert module.validate_grid_file(invalid_path, site, 0.05) == (
        False,
        "shape",
    )


def test_output_audit_rejects_missing_and_empty_products(tmp_path):
    module = load_output_audit()
    missing = tmp_path / "missing.csv"
    empty = tmp_path / "empty.png"
    empty.touch()
    assert module.audit_nonempty_files([missing, empty]) == [
        f"missing_file:{missing}",
        f"empty_file:{empty}",
    ]


def approved_gapfill_row(tmp_path):
    paths = {
        name: tmp_path / f"{name}.tif"
        for name in ("raw_path", "filled_path", "mask_path")
    }
    for path in paths.values():
        path.write_bytes(b"nonempty")
    return {
        "series": "modis_ndvi",
        "site_id": "US-Mo3",
        "date": "2020-01-09",
        **{name: str(path) for name, path in paths.items()},
        "window_size": "31",
        "window_basis": "calendar_days",
        "polynomial_order": "2",
        "minimum_valid": "5",
        "require_both_sides": "true",
        "allow_edge_extrapolation": "false",
        "raw_valid_fraction": "0.5",
        "filled_valid_fraction": "0.6",
        "filled_pixels": "10",
        "rejected_out_of_range_pixels": "0",
        "observed_values_preserved": "true",
        "status": "gap_filled",
        "processing_version": (
            "sg_gapfill_mcd43a4_all_processed_sg31_min5_0p001_v3"
        ),
    }


def valid_model_manifest(tmp_path):
    fingerprints = []
    for index in range(8):
        path = tmp_path / f"fingerprint_{index}.tif"
        path.write_bytes(bytes([index]))
        fingerprints.append(
            {
                "path": str(path),
                "size": 1,
                "mtime_ns": path.stat().st_mtime_ns,
                "sha256": hashlib.sha256(bytes([index])).hexdigest(),
            }
        )
    return {
        "cache_key": "a" * 24,
        "site_id": "US-Mo3",
        "target": "lst",
        "reference_dates": ["2020-01-01", "2020-02-01"],
        "scene_ids": ["A", "B"],
        "parameters": {
            "window_radius": 25,
            "patch_size": 200,
            "method": "zero_bias",
        },
        "reference_support": {
            "clear_fraction_min": 0.8,
            "joint_valid_pixels": 100,
            "joint_valid_fraction": 0.01,
        },
        "ubestarfm": {
            "version": "3.0.0.dev0",
            "commit": "a" * 40,
            "repo": "/fixture/ubESTARFM",
        },
        "fingerprints": fingerprints,
    }


def make_fused_raster(tmp_path, tags):
    path = tmp_path / "fused.tif"
    profile = {
        "driver": "GTiff",
        "width": 2,
        "height": 2,
        "count": 1,
        "dtype": "float32",
        "crs": "EPSG:4326",
        "transform": from_origin(0, 2, 1, 1),
        "nodata": np.nan,
    }
    with rasterio.open(path, "w", **profile) as dataset:
        dataset.write(np.ones((2, 2), dtype=np.float32), 1)
        dataset.update_tags(**tags)
    return path


def test_gapfill_audit_requires_approved_settings(tmp_path):
    module = load_output_audit()
    row = approved_gapfill_row(tmp_path)
    assert module.audit_gapfill_rows([row]) == []
    changed = row | {"window_size": "15"}
    assert module.audit_gapfill_rows([changed]) == [
        "invalid_gapfill_window:modis_ndvi/US-Mo3/2020-01-09"
    ]


def test_gapfill_audit_requires_viirs_all_processed_version(tmp_path):
    module = load_output_audit()
    row = approved_gapfill_row(tmp_path) | {
        "series": "viirs_ndvi",
        "window_size": "17",
        "processing_version": (
            "sg_gapfill_vnp43ia4_all_processed_0p001_v2"
        ),
    }
    assert module.audit_gapfill_rows([row]) == []
    changed = row | {"processing_version": "sg_gapfill_v1"}
    assert module.audit_gapfill_rows([changed]) == [
        "invalid_gapfill_processing_version:"
        "viirs_ndvi/US-Mo3/2020-01-09"
    ]


def test_gapfill_audit_rejects_non_target_landsat_wrs(tmp_path):
    module = load_output_audit()
    row = approved_gapfill_row(tmp_path) | {
        "series": "landsat_lst",
        "scene_id": "1_LC08_024033_20200109",
        "wrs_path": "024",
        "wrs_row": "033",
        "window_size": "91",
        "window_basis": "calendar_days",
        "window_observation_count": "7",
        "minimum_valid": "3",
        "processing_version": (
            "sg_gapfill_landsat_lst_sg3m_min3_target_wrs_v1"
        ),
    }
    assert module.audit_gapfill_rows(
        [row],
        target_wrs_by_site={"US-Mo3": (25, 33)},
    ) == [
        (
            "unexpected_landsat_wrs:"
            "landsat_lst/US-Mo3/2020-01-09/"
            "1_LC08_024033_20200109"
        )
    ]


def test_gapfill_audit_requires_landsat_ndvi_sg3m_contract(tmp_path):
    module = load_output_audit()
    row = approved_gapfill_row(tmp_path) | {
        "series": "landsat_ndvi",
        "scene_id": "1_LC08_025033_20200109",
        "wrs_path": "025",
        "wrs_row": "033",
        "window_size": "91",
        "window_basis": "calendar_days",
        "window_observation_count": "7",
        "minimum_valid": "3",
        "processing_version": (
            "sg_gapfill_landsat_ndvi_sg3m_min3_target_wrs_v3"
        ),
    }
    assert module.audit_gapfill_rows(
        [row],
        target_wrs_by_site={"US-Mo3": (25, 33)},
    ) == []


def test_model_manifest_requires_runtime_identity(tmp_path):
    module = load_output_audit()
    manifest = valid_model_manifest(tmp_path)
    assert module.audit_model_manifest(manifest) == []
    del manifest["ubestarfm"]["commit"]
    assert module.audit_model_manifest(manifest) == [
        "missing_model_provenance:ubestarfm.commit"
    ]


def test_model_manifest_requires_target_wrs_lineage(tmp_path):
    module = load_output_audit()
    manifest = valid_model_manifest(tmp_path) | {
        "scene_ids": [
            "1_LC08_025033_20200101",
            "1_LC08_025033_20200201",
        ],
        "landsat_wrs": {"path": "025", "row": "033"},
        "processing_version": (
            "python_ubestarfm_target_wrs_dual_lst_sg31_sg3m_v4"
        ),
    }
    assert module.audit_model_manifest(
        manifest,
        expected_wrs=(25, 33),
    ) == []
    manifest["scene_ids"][1] = "1_LC08_024033_20200201"
    assert module.audit_model_manifest(
        manifest,
        expected_wrs=(25, 33),
    ) == [
        "unexpected_model_reference_wrs:1_LC08_024033_20200201"
    ]


def test_fusion_output_requires_raw_mask_metadata(tmp_path):
    module = load_output_audit()
    path = make_fused_raster(tmp_path, tags={"processing_version": "x"})
    assert module.audit_fusion_raster_tags(path, "gapfilled") == [
        f"missing_fusion_tag:{path}:raw_target_mask"
    ]
