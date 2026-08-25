#!/usr/bin/env python3
"""
Script: test_gee_products.py
Objective: Verify product specifications, quality policies, scaling constants, and Earth Engine-independent timing helpers.
Author: Yi Yu, OpenAI Codex
Created: 2026-06-20
Last updated: 2026-08-25
Inputs: Product definitions and deterministic scalar values.
Outputs: Pytest pass or failure status.
Usage: pytest -q /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/tests/test_gee_products.py
Dependencies: pytest
"""

from datetime import date, datetime, timezone

import pytest

from gee_products import (
    LANDSAT_LST_OFFSET,
    LANDSAT_LST_SCALE,
    LANDSAT_SR_OFFSET,
    LANDSAT_SR_SCALE,
    MCD43A4_MAX_PROCESSED_MANDATORY_QUALITY,
    MCD43A4_QUALITY_POLICY,
    VNP43IA4_MAX_PROCESSED_MANDATORY_QUALITY,
    VNP43IA4_QUALITY_POLICY,
    landsat_lst_from_dn,
    landsat_reflectance_from_dn,
    mcd43a4_mandatory_quality_is_processed,
    nearest_smap_timestamp,
    product_spec,
    vnp43ia4_mandatory_quality_is_processed,
)


def test_landsat_scaling():
    assert landsat_reflectance_from_dn(10000) == pytest.approx(0.075)
    assert landsat_lst_from_dn(30000) == pytest.approx(251.5406)
    assert LANDSAT_SR_SCALE == 0.0000275
    assert LANDSAT_SR_OFFSET == -0.2
    assert LANDSAT_LST_SCALE == 0.00341802
    assert LANDSAT_LST_OFFSET == 149.0


def test_two_step_product_specs():
    assert product_spec("modis_ndvi").intermediate_resolution == 0.005
    assert product_spec("viirs_ndvi").intermediate_resolution == 0.005
    assert product_spec("modis_lst").intermediate_resolution == 0.01
    assert product_spec("smap").intermediate_resolution == 0.1
    assert product_spec("smap").resampling_for(
        "fusion",
        "sm_surface",
    ) == "bilinear"
    assert product_spec("modis_ndvi").resampling_for(
        "fusion",
        "MODIS_NDVI_NBAR",
    ) == "nearest"
    assert product_spec("modis_lst").resampling_for(
        "moderate",
        "QC",
    ) == "nearest"


def test_product_spec_rejects_unknown_product_and_band():
    with pytest.raises(ValueError, match="Unknown product"):
        product_spec("unknown")
    with pytest.raises(KeyError, match="No fusion resampling rule"):
        product_spec("smap").resampling_for("fusion", "unknown")


def test_mcd43a4_accepts_all_processed_inversions_but_not_fill():
    assert MCD43A4_MAX_PROCESSED_MANDATORY_QUALITY == 1
    assert MCD43A4_QUALITY_POLICY == "full_and_magnitude_inversions"
    assert mcd43a4_mandatory_quality_is_processed(0)
    assert mcd43a4_mandatory_quality_is_processed(1)
    assert not mcd43a4_mandatory_quality_is_processed(2)
    assert not mcd43a4_mandatory_quality_is_processed(255)
    assert (
        product_spec("modis_ndvi").processing_version
        == "native_to_wgs84_0p005_all_processed_v2"
    )


def test_vnp43ia4_accepts_all_processed_inversions_but_not_fill():
    assert VNP43IA4_MAX_PROCESSED_MANDATORY_QUALITY == 1
    assert VNP43IA4_QUALITY_POLICY == "full_and_magnitude_inversions"
    assert vnp43ia4_mandatory_quality_is_processed(0)
    assert vnp43ia4_mandatory_quality_is_processed(1)
    assert not vnp43ia4_mandatory_quality_is_processed(2)
    assert not vnp43ia4_mandatory_quality_is_processed(255)
    assert (
        product_spec("viirs_ndvi").processing_version
        == "native_to_wgs84_0p005_all_processed_v2"
    )


def test_nearest_smap_timestamp_prefers_closest_time():
    candidates = [
        datetime(2020, 1, 1, 0, 0, tzinfo=timezone.utc),
        datetime(2020, 1, 1, 3, 0, tzinfo=timezone.utc),
        datetime(2020, 1, 1, 6, 0, tzinfo=timezone.utc),
    ]
    selected, difference_hours = nearest_smap_timestamp(
        date(2020, 1, 1),
        longitude=100.37223,
        candidates=candidates,
    )
    assert selected == candidates[1]
    assert difference_hours == pytest.approx(0.308518)
