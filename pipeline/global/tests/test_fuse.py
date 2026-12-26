#!/usr/bin/env python3
"""
Script: test_fuse.py
Objective: Check the reference pairs, model caches, batches, masks, and outputs of the fusion.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-06-22
Last updated: 2026-12-25
Inputs: Synthetic rasters and manifests, and the ubESTARFM checkout named in UBESTARFM_REPO (optional).
Outputs: Test results of pytest.
Usage: python -m pytest pipeline/global/tests/test_fuse.py
Dependencies: pytest and the packages of step 4.1
"""

import csv
from datetime import date
import importlib.util
import json
import os
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import pytest
import rasterio
from rasterio.transform import from_origin

from fusion_common import (
    ReferencePair,
    ReferenceRecord,
    add_ubestarfm_to_path,
    apply_raw_mask_and_range,
    assign_targets_to_pairs,
    build_model_manifest,
    cache_key,
    chunked,
    file_fingerprint,
    load_fusion_config,
    manifest_matches,
    select_reference_records,
    ubestarfm_identity,
)
from global_common import Site


ROOT = Path(__file__).resolve().parents[1]

needs_ubestarfm = pytest.mark.skipif(
    not os.environ.get("UBESTARFM_REPO"),
    reason="Set UBESTARFM_REPO to a Git checkout of ubESTARFM to run this test.",
)


def load_fusion_module():
    script = ROOT / "step4.1_fuse_lst_ndvi.py"
    spec = importlib.util.spec_from_file_location("global_fuse_cli", script)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Unable to load fusion script: {script}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def test_approved_fusion_configuration():
    config = load_fusion_config(ROOT / "workflow_config.yaml")
    assert config["method"] == "zero_bias"
    assert config["window_radius"] == 25
    assert config["patch_size"] == 200
    assert config["workers"] == 25
    assert config["target_batch_size"] == 16
    assert config["clear_fraction_min"] == pytest.approx(0.80)
    assert config["sg"]["daily_window_days"] == 17
    assert config["sg"]["daily_half_window_days"] == 8
    assert config["sg"]["daily_min_valid"] == 5
    assert config["sg"]["landsat_window_scenes"] == 5
    assert config["sg"]["landsat_half_window_scenes"] == 2
    assert config["sg"]["landsat_min_valid"] == 3
    assert config["sg"]["modis_lst_window_days"] == 31
    assert config["sg"]["modis_lst_half_window_days"] == 15
    assert config["sg"]["modis_lst_min_valid"] == 5
    assert config["sg"]["modis_ndvi_window_days"] == 31
    assert config["sg"]["modis_ndvi_half_window_days"] == 15
    assert config["sg"]["modis_ndvi_min_valid"] == 5
    assert config["sg"]["landsat_lst_window_days"] == 91
    assert config["sg"]["landsat_lst_half_window_days"] == 45
    assert config["sg"]["landsat_lst_min_valid"] == 3
    assert config["sg"]["landsat_ndvi_window_days"] == 91
    assert config["sg"]["landsat_ndvi_half_window_days"] == 45
    assert config["sg"]["landsat_ndvi_min_valid"] == 3
    assert config["sg"]["polynomial_order"] == 2
    assert config["sg"]["require_both_sides"] is True


def test_fusion_versions_encode_source_specific_sg_contracts():
    module = load_fusion_module()
    assert module.processing_version_for_target("lst").endswith(
        "lst_sg31_sg3m_v4"
    )
    assert (
        module.processing_version_for_target("ndvi", "modis")
        == "python_ubestarfm_modis_ndvi_sg31_sg3m_v4"
    )
    assert (
        module.processing_version_for_target("ndvi", "viirs")
        == "python_ubestarfm_viirs_ndvi_sg17_sg3m_v4"
    )


@needs_ubestarfm
def test_ubestarfm_identity_uses_local_repository():
    config = load_fusion_config(ROOT / "workflow_config.yaml")
    identity = ubestarfm_identity(config)
    assert identity["package"] == "ubestarfm"
    assert identity["version"]
    assert len(identity["commit"]) == 40
    assert identity["repo"] == str(Path(os.environ["UBESTARFM_REPO"]).resolve())


def test_cache_key_changes_with_input_content(tmp_path):
    path = tmp_path / "input.tif"
    path.write_bytes(b"first")
    first = file_fingerprint(path)
    path.write_bytes(b"second")
    second = file_fingerprint(path)
    assert first["sha256"] != second["sha256"]


def test_cache_manifest_invalidates_parameters(tmp_path):
    files = [tmp_path / f"{index}.tif" for index in range(8)]
    for index, path in enumerate(files):
        path.write_bytes(bytes([index]))
    manifest = build_model_manifest(
        site_id="US-Mo3",
        target="lst",
        ndvi_source=None,
        reference_dates=("2020-01-01", "2020-02-01"),
        scene_ids=("A", "B"),
        training_paths=files[:4],
        mask_paths=files[4:],
        parameters={
            "window_radius": 25,
            "patch_size": 200,
            "method": "zero_bias",
        },
        identity={
            "version": "3",
            "commit": "a" * 40,
            "repo": "/repo",
        },
    )
    changed = manifest | {
        "parameters": manifest["parameters"] | {"window_radius": 24}
    }
    assert not manifest_matches(manifest, changed)
    assert cache_key(manifest) != cache_key(changed)


def reference(tmp_path, day, raw_fraction):
    paths = [
        tmp_path / f"{day}_{name}.tif"
        for name in (
            "raw_fine",
            "filled_fine",
            "fine_mask",
            "raw_coarse",
            "filled_coarse",
            "coarse_mask",
        )
    ]
    for path in paths:
        path.write_bytes(b"fixture")
    return ReferenceRecord(
        date=date.fromisoformat(day),
        scene_id=f"SCENE_{day}",
        raw_fine_path=paths[0],
        filled_fine_path=paths[1],
        fine_mask_path=paths[2],
        raw_coarse_path=paths[3],
        filled_coarse_path=paths[4],
        coarse_mask_path=paths[5],
        raw_valid_fraction=raw_fraction,
    )


def test_reference_selection_uses_raw_fraction(tmp_path):
    candidates = [
        reference(tmp_path, "2020-01-01", raw_fraction=0.65),
        reference(tmp_path, "2020-01-10", raw_fraction=0.66),
        reference(tmp_path, "2020-01-20", raw_fraction=0.90),
    ]
    selected = select_reference_records(
        candidates,
        minimum_fraction=0.66,
    )
    assert [item.date.isoformat() for item in selected] == [
        "2020-01-10",
        "2020-01-20",
    ]


def test_pair_ownership_is_half_open_and_has_no_extrapolation(tmp_path):
    references = [
        reference(tmp_path, "2020-01-01", 0.9),
        reference(tmp_path, "2020-01-10", 0.9),
        reference(tmp_path, "2020-01-20", 0.9),
    ]
    targets = [date(2019, 12, 31)] + [
        date(2020, 1, day) for day in range(1, 22)
    ]
    assignments = assign_targets_to_pairs(references, targets)
    first_pair = ReferencePair(references[0], references[1])
    second_pair = ReferencePair(references[1], references[2])
    assert assignments[first_pair] == [
        date(2020, 1, day) for day in range(1, 10)
    ]
    assert assignments[second_pair] == [
        date(2020, 1, day) for day in range(10, 20)
    ]
    assigned = [
        day
        for days in assignments.values()
        for day in days
    ]
    assert date(2019, 12, 31) not in assigned
    assert date(2020, 1, 20) not in assigned


def test_target_batches_preserve_order():
    values = list(range(35))
    assert list(chunked(values, 16)) == [
        list(range(16)),
        list(range(16, 32)),
        list(range(32, 35)),
    ]


def test_final_output_uses_original_target_mask():
    prediction = np.array([[280.0, 290.0], [300.0, 310.0]])
    raw_mask = np.array([[1, 0], [1, 1]], dtype=np.uint8)
    result = apply_raw_mask_and_range(
        prediction,
        raw_mask,
        (250.0, 305.0),
    )
    assert result[0, 0] == 280.0
    assert np.isnan(result[0, 1])
    assert result[1, 0] == 300.0
    assert np.isnan(result[1, 1])


def test_fusion_output_path_contract(tmp_path):
    module = load_fusion_module()
    gapfilled = module.fusion_output_path(
        tmp_path,
        target="ndvi",
        ndvi_source="viirs",
        site_id="US-Mo3",
        day=date(2020, 1, 5),
    )
    masked = module.fusion_output_path(
        tmp_path,
        target="ndvi",
        ndvi_source="viirs",
        site_id="US-Mo3",
        day=date(2020, 1, 5),
        variant="masked",
    )
    assert gapfilled == (
        tmp_path / "fused_gapfilled" / "ndvi" / "viirs"
        / "US-Mo3" / "2020"
        / "fused_gapfilled_ndvi_viirs_US-Mo3_20200105_0p001.tif"
    )
    assert masked == (
        tmp_path / "fused_masked" / "ndvi" / "viirs"
        / "US-Mo3" / "2020"
        / "fused_masked_ndvi_viirs_US-Mo3_20200105_0p001.tif"
    )


def test_lst_rejects_ndvi_source():
    module = load_fusion_module()
    with pytest.raises(ValueError, match="not accepted for LST"):
        module.validate_target_arguments("lst", "modis")


def test_reference_wrs_guard_rejects_wrong_scene(tmp_path):
    module = load_fusion_module()
    record = module.InventoryRecord(
        date=date(2020, 1, 1),
        scene_id="1_LC08_024033_20200101",
        raw_path=tmp_path / "raw.tif",
        filled_path=tmp_path / "filled.tif",
        mask_path=tmp_path / "mask.tif",
        raw_valid_fraction=0.9,
    )
    with pytest.raises(ValueError, match="expected 025/033"):
        module.validate_reference_wrs(
            [record],
            expected_wrs=(25, 33),
            site_id="US-Mo3",
        )


class FakeEngine:
    def __init__(self):
        self.train_calls = []
        self.predict_calls = []

    def train(self, fine_1, fine_2, coarse_1, coarse_2, **parameters):
        self.train_calls.append(
            (fine_1, fine_2, coarse_1, coarse_2, parameters)
        )
        return {"pair": (str(fine_1), str(fine_2))}

    def predict_batch(
        self,
        model,
        coarse_targets,
        *,
        value_range,
        workers,
    ):
        targets = list(coarse_targets)
        self.predict_calls.append(
            (model, targets, value_range, workers)
        )
        results = []
        for target in targets:
            with rasterio.open(target) as source:
                values = source.read(1).astype(np.float64)
                profile = source.profile.copy()
            results.append(SimpleNamespace(values=values, profile=profile))
        return results

    def save_model(self, model, path):
        Path(path).write_text(json.dumps(model), encoding="utf-8")

    def load_model(self, path):
        return json.loads(Path(path).read_text(encoding="utf-8"))


def write_test_raster(path, values, description):
    path.parent.mkdir(parents=True, exist_ok=True)
    profile = {
        "driver": "GTiff",
        "height": values.shape[0],
        "width": values.shape[1],
        "count": 1,
        "dtype": "float32",
        "crs": "EPSG:4326",
        "transform": from_origin(0.0, 0.004, 0.001, 0.001),
        "nodata": np.nan,
    }
    with rasterio.open(path, "w", **profile) as output:
        output.write(values.astype(np.float32), 1)
        output.set_band_description(1, description)


def write_gapfill_inventory(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "site_id",
        "series",
        "date",
        "scene_id",
        "raw_path",
        "filled_path",
        "mask_path",
        "raw_valid_fraction",
        "status",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def test_injected_engine_batches_masks_and_reuses_cache(tmp_path):
    module = load_fusion_module()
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
    values = np.full((4, 4), 0.5, dtype=np.float32)
    inventory_root = tmp_path / "inventory" / "gapfill"
    coarse_rows = []
    for day_number in [*range(1, 18), 20]:
        day = date(2020, 1, day_number)
        raw = tmp_path / "inputs" / f"coarse_raw_{day:%Y%m%d}.tif"
        filled = tmp_path / "inputs" / f"coarse_sg_{day:%Y%m%d}.tif"
        mask = tmp_path / "inputs" / f"coarse_mask_{day:%Y%m%d}.tif"
        target_mask = np.ones((4, 4), dtype=np.float32)
        if day_number == 2:
            target_mask[0, 1] = 0
        write_test_raster(raw, values, "VIIRS_NDVI_NBAR")
        write_test_raster(filled, values, "VIIRS_NDVI_NBAR")
        write_test_raster(mask, target_mask, "raw_observed_mask")
        coarse_rows.append(
            {
                "site_id": site.site_id,
                "series": "viirs_ndvi",
                "date": day.isoformat(),
                "scene_id": "",
                "raw_path": raw,
                "filled_path": filled,
                "mask_path": mask,
                "raw_valid_fraction": target_mask.mean(),
                "status": "gap_filled",
            }
        )
    fine_rows = []
    for day_number, scene_id in ((1, "LC08_A"), (20, "LC09_B")):
        day = date(2020, 1, day_number)
        raw = tmp_path / "inputs" / f"fine_raw_{scene_id}.tif"
        filled = tmp_path / "inputs" / f"fine_sg_{scene_id}.tif"
        mask = tmp_path / "inputs" / f"fine_mask_{scene_id}.tif"
        write_test_raster(raw, values, "ndvi")
        write_test_raster(filled, values, "ndvi")
        write_test_raster(mask, np.ones((4, 4)), "raw_observed_mask")
        fine_rows.append(
            {
                "site_id": site.site_id,
                "series": "landsat_ndvi",
                "date": day.isoformat(),
                "scene_id": scene_id,
                "raw_path": raw,
                "filled_path": filled,
                "mask_path": mask,
                "raw_valid_fraction": 0.9,
                "status": "gap_filled",
            }
        )
    write_gapfill_inventory(
        inventory_root / "viirs_ndvi_US-Mo3_fixture.csv",
        coarse_rows,
    )
    write_gapfill_inventory(
        inventory_root / "landsat_ndvi_US-Mo3_fixture.csv",
        fine_rows,
    )
    config = load_fusion_config(ROOT / "workflow_config.yaml")
    identity = {
        "package": "ubestarfm",
        "version": "fixture",
        "commit": "f" * 40,
        "repo": "/fixture/ubESTARFM",
    }
    fake = FakeEngine()
    engine = module.FusionEngine(
        train=fake.train,
        predict_batch=fake.predict_batch,
        save_model=fake.save_model,
        load_model=fake.load_model,
    )
    rows = module.run_fusion(
        site=site,
        scratch_root=tmp_path,
        config=config,
        target="ndvi",
        ndvi_source="viirs",
        start=date(2020, 1, 1),
        end=date(2020, 1, 17),
        workers=2,
        target_batch_size=16,
        overwrite=False,
        engine=engine,
        identity=identity,
    )
    assert len(fake.train_calls) == 1
    assert [len(call[1]) for call in fake.predict_calls] == [16, 1]
    assert [Path(path).name for path in fake.predict_calls[0][1]][:2] == [
        "coarse_sg_20200101.tif",
        "coarse_sg_20200102.tif",
    ]
    assert len(rows) == 17
    assert {row["cache_status"] for row in rows} == {"trained"}
    manifest = json.loads(
        Path(rows[0]["manifest_path"]).read_text(encoding="utf-8")
    )
    assert manifest["cache_key"] == rows[0]["cache_key"]
    gapfilled_output = Path(rows[1]["gapfilled_output_path"])
    with rasterio.open(gapfilled_output) as source:
        result = source.read(1)
        assert result[0, 1] == pytest.approx(0.5)
        assert source.tags()["fusion_variant"] == "gapfilled"
    masked_output = Path(rows[1]["masked_output_path"])
    with rasterio.open(masked_output) as source:
        result = source.read(1)
        assert np.isnan(result[0, 1])
        assert result[0, 0] == pytest.approx(0.5)
        assert source.tags()["fusion_variant"] == "masked"
    assert rows[1]["output_path"] == rows[1]["gapfilled_output_path"]

    skipped = FakeEngine()
    skipped_engine = module.FusionEngine(
        train=skipped.train,
        predict_batch=skipped.predict_batch,
        save_model=skipped.save_model,
        load_model=skipped.load_model,
    )
    skipped_rows = module.run_fusion(
        site=site,
        scratch_root=tmp_path,
        config=config,
        target="ndvi",
        ndvi_source="viirs",
        start=date(2020, 1, 1),
        end=date(2020, 1, 17),
        workers=2,
        target_batch_size=16,
        overwrite=False,
        engine=skipped_engine,
        identity=identity,
    )
    assert not skipped.train_calls
    assert not skipped.predict_calls
    assert {row["status"] for row in skipped_rows} == {"skipped_valid"}

    cached = FakeEngine()
    cached_engine = module.FusionEngine(
        train=cached.train,
        predict_batch=cached.predict_batch,
        save_model=cached.save_model,
        load_model=cached.load_model,
    )
    rerun = module.run_fusion(
        site=site,
        scratch_root=tmp_path,
        config=config,
        target="ndvi",
        ndvi_source="viirs",
        start=date(2020, 1, 1),
        end=date(2020, 1, 17),
        workers=2,
        target_batch_size=16,
        overwrite=True,
        engine=cached_engine,
        identity=identity,
    )
    assert not cached.train_calls
    assert {row["cache_status"] for row in rerun} == {"loaded"}
    assert all(row["reference_date_1"] == "2020-01-01" for row in rerun)
    assert all(row["reference_date_2"] == "2020-01-20" for row in rerun)


@needs_ubestarfm
def test_local_ubestarfm_fixture_runs():
    config = load_fusion_config(ROOT / "workflow_config.yaml")
    add_ubestarfm_to_path(config)
    from ubestarfm import predict_batch, train

    repo = Path(config["paths"]["ubestarfm_repo"])
    data = repo / "inst" / "extdata"
    model = train(
        data / "Landsat_LST_cloudrm_20160205.tif",
        data / "Landsat_LST_cloudrm_20160308.tif",
        data / "MOD11A1_LST_cloudrm_20160205.tif",
        data / "MOD11A1_LST_cloudrm_20160308.tif",
        window_radius=2,
        patch_size=200,
        workers=2,
    )
    prediction = predict_batch(
        model,
        [data / "MOD11A1_LST_cloudrm_20160218.tif"],
        value_range=(250, 350),
        workers=2,
    )[0]
    assert prediction.values.shape == (400, 400)
    assert np.isfinite(prediction.values).any()


@needs_ubestarfm
def test_real_engine_fusion_pilot_reuses_cache_and_target_mask(tmp_path):
    module = load_fusion_module()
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
    inventory_root = tmp_path / "inventory" / "gapfill"
    spatial = np.arange(16, dtype=np.float32).reshape(4, 4) * 0.001
    coarse_rows = []
    for day_number, base in ((1, 0.20), (2, 0.25), (4, 0.40)):
        day = date(2020, 1, day_number)
        values = spatial + base
        mask_values = np.ones((4, 4), dtype=np.float32)
        if day_number == 2:
            mask_values[2, 1] = 0
        raw = tmp_path / "pilot" / f"coarse_raw_{day:%Y%m%d}.tif"
        filled = tmp_path / "pilot" / f"coarse_sg_{day:%Y%m%d}.tif"
        mask = tmp_path / "pilot" / f"coarse_mask_{day:%Y%m%d}.tif"
        write_test_raster(raw, values, "MODIS_NDVI_NBAR")
        write_test_raster(filled, values, "MODIS_NDVI_NBAR")
        write_test_raster(mask, mask_values, "raw_observed_mask")
        coarse_rows.append(
            {
                "site_id": site.site_id,
                "series": "modis_ndvi",
                "date": day.isoformat(),
                "scene_id": "",
                "raw_path": raw,
                "filled_path": filled,
                "mask_path": mask,
                "raw_valid_fraction": mask_values.mean(),
                "status": "gap_filled",
            }
        )
    fine_rows = []
    for day_number, base, scene_id in (
        (1, 0.25, "LC08_A"),
        (4, 0.45, "LC09_B"),
    ):
        day = date(2020, 1, day_number)
        values = spatial + base
        raw = tmp_path / "pilot" / f"fine_raw_{scene_id}.tif"
        filled = tmp_path / "pilot" / f"fine_sg_{scene_id}.tif"
        mask = tmp_path / "pilot" / f"fine_mask_{scene_id}.tif"
        write_test_raster(raw, values, "ndvi")
        write_test_raster(filled, values, "ndvi")
        write_test_raster(mask, np.ones((4, 4)), "raw_observed_mask")
        fine_rows.append(
            {
                "site_id": site.site_id,
                "series": "landsat_ndvi",
                "date": day.isoformat(),
                "scene_id": scene_id,
                "raw_path": raw,
                "filled_path": filled,
                "mask_path": mask,
                "raw_valid_fraction": 0.9,
                "status": "gap_filled",
            }
        )
    write_gapfill_inventory(
        inventory_root / "modis_ndvi_US-Mo3_pilot.csv",
        coarse_rows,
    )
    write_gapfill_inventory(
        inventory_root / "landsat_ndvi_US-Mo3_pilot.csv",
        fine_rows,
    )
    config = load_fusion_config(ROOT / "workflow_config.yaml") | {
        "window_radius": 1,
        "patch_size": 4,
    }
    first = module.run_fusion(
        site=site,
        scratch_root=tmp_path,
        config=config,
        target="ndvi",
        ndvi_source="modis",
        start=date(2020, 1, 1),
        end=date(2020, 1, 2),
        workers=2,
        target_batch_size=2,
        overwrite=False,
    )
    assert len(first) == 2
    assert {row["cache_status"] for row in first} == {"trained"}
    gapfilled_target = Path(first[1]["gapfilled_output_path"])
    with rasterio.open(gapfilled_target) as source:
        values = source.read(1)
        assert np.isfinite(values).sum() == 16
        assert np.nanmin(values) >= -1
    masked_target = Path(first[1]["masked_output_path"])
    with rasterio.open(masked_target) as source:
        values = source.read(1)
        assert np.isnan(values[2, 1])
        assert np.isfinite(values).sum() == 15
        assert np.nanmin(values) >= -1
        assert np.nanmax(values) <= 1
    second = module.run_fusion(
        site=site,
        scratch_root=tmp_path,
        config=config,
        target="ndvi",
        ndvi_source="modis",
        start=date(2020, 1, 1),
        end=date(2020, 1, 2),
        workers=2,
        target_batch_size=2,
        overwrite=True,
    )
    assert {row["cache_status"] for row in second} == {"loaded"}
