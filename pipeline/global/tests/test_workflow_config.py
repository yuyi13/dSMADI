#!/usr/bin/env python3
"""
Script: test_workflow_config.py
Objective: Check that the entries marked [record] in workflow_config.yaml agree with the values fixed in the code.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-22
Last updated: 2026-12-25
Inputs: workflow_config.yaml and the scripts of the workflow.
Outputs: Test results of pytest.
Usage: python -m pytest pipeline/global/tests/test_workflow_config.py
Dependencies: pytest, pyyaml, and the packages of steps 1.3 and 3.1
"""

import importlib.util
from pathlib import Path
import re
import sys

import pytest
import yaml

import gee_products


ROOT = Path(__file__).resolve().parents[1]
SETTINGS = yaml.safe_load(
    (ROOT / "workflow_config.yaml").read_text(encoding="utf-8")
)


def load_step(name: str):
    """Load one step as a module without running it."""
    spec = importlib.util.spec_from_file_location(name, ROOT / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def test_collections_agree_with_the_downloads():
    products = SETTINGS["products"]
    for key in ("modis_lst", "modis_ndvi", "viirs_ndvi", "smap"):
        assert gee_products.PRODUCT_SPECS[key].collection == products[key]
    era5 = load_step("step1.3_download_era5_net_radiation")
    assert era5.DATASET_ID == products["era5_netrad"]
    code = "".join(
        path.read_text(encoding="utf-8")
        for path in (
            ROOT / "functions" / "gee_products.py",
            ROOT / "step1.2_download_satellite_inputs.py",
        )
    )
    assert set(re.findall(r"LANDSAT/LC0\d/C02/T1_L2", code)) == {
        products["landsat8"],
        products["landsat9"],
    }


def test_grids_agree_with_the_downloads_and_the_gap_filling():
    grids = SETTINGS["grids"]
    specs = gee_products.PRODUCT_SPECS
    ndvi = grids["ndvi_intermediate_resolution_degrees"]
    assert specs["modis_ndvi"].intermediate_resolution == ndvi
    assert specs["viirs_ndvi"].intermediate_resolution == ndvi
    assert (
        specs["modis_lst"].intermediate_resolution
        == grids["lst_intermediate_resolution_degrees"]
    )
    assert (
        specs["smap"].intermediate_resolution
        == grids["smap_intermediate_resolution_degrees"]
    )
    gap_filling = load_step("step3.1_fill_temporal_gaps")
    assert set(gap_filling.SUPPORTED_RESOLUTIONS) == {
        grids["fusion_resolution_degrees"],
        grids["moderate_resolution_degrees"],
    }


def test_quality_rules_agree_with_the_downloads():
    policies = SETTINGS["quality_policies"]
    assert (
        gee_products.MCD43A4_QUALITY_POLICY == policies["mcd43a4_mandatory_qa"]
    )
    assert (
        gee_products.VNP43IA4_QUALITY_POLICY
        == policies["vnp43ia4_mandatory_qa"]
    )
    fusion = SETTINGS["fusion"]
    for key in ("modis_ndvi", "viirs_ndvi"):
        assert gee_products.PRODUCT_SPECS[key].value_range == (
            fusion["ndvi_min"],
            fusion["ndvi_max"],
        )


def test_value_ranges_agree_with_the_gap_filling():
    gap_filling = load_step("step3.1_fill_temporal_gaps")
    fusion = SETTINGS["fusion"]
    for name, series in gap_filling.SERIES.items():
        variable = name.split("_")[1]
        assert series["value_range"] == (
            fusion[f"{variable}_min"],
            fusion[f"{variable}_max"],
        )


def test_net_radiation_record_agrees_with_the_download():
    record = SETTINGS["era5_netrad"]
    era5 = load_step("step1.3_download_era5_net_radiation")
    assert era5.SOLAR_BAND == record["solar_band"]
    assert era5.THERMAL_BAND == record["thermal_band"]
    # 3600 J m-2 accumulated over the interval of the record is a mean flux of 1 W m-2.
    assert era5.net_radiation_w_m2(
        record["interval_seconds"],
        0.0,
    ) == pytest.approx(1.0)


def test_default_ndvi_source_agrees_with_the_index_steps():
    default = SETTINGS["fusion"]["default_ndvi_source"]
    for name in (
        "step5.1_calculate_smadi.R",
        "step6.1_evaluate_at_towers.R",
        "step6.2_plot_evaluation.R",
    ):
        code = (ROOT / name).read_text(encoding="utf-8")
        assert re.findall(r'ndvi_source\s+= "(\w+)"', code) == [default], name
