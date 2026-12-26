#!/usr/bin/env python3
"""
Script: test_prepare_fluxnet.py
Objective: Check the tower LST, soil moisture, latent heat, and solar-time calculations.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-06-20
Last updated: 2026-12-25
Inputs: Synthetic FLUXNET records.
Outputs: Test results of pytest.
Usage: python -m pytest pipeline/global/tests/test_prepare_fluxnet.py
Dependencies: pytest and the packages of step 2.3
"""

from datetime import datetime, timezone
import importlib.util
import math
from pathlib import Path
import sys

import pytest


ROOT = Path(__file__).resolve().parents[1]


def load_module():
    spec = importlib.util.spec_from_file_location(
        "prepare_fluxnet",
        ROOT / "step2.3_prepare_tower_data.py",
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["prepare_fluxnet"] = module
    spec.loader.exec_module(module)
    return module


def test_radiometric_lst():
    module = load_module()
    result = module.radiometric_lst(
        lw_out=420.0,
        lw_in=330.0,
        emissivity=0.97,
    )
    expected = (
        (420 - 0.03 * 330)
        / (5.670374e-8 * 0.97)
    ) ** 0.25
    assert result == pytest.approx(expected)


def test_tower_sm_uses_first_valid_channel():
    module = load_module()
    row = {"SWC_F_MDS_1": -9999, "SWC_F_MDS_2": 0.24}
    assert module.select_tower_sm(
        row,
        ["SWC_F_MDS_1", "SWC_F_MDS_2"],
    ) == (0.24, "SWC_F_MDS_2")


def test_actual_le_prefers_corrected_then_qc_fallback():
    module = load_module()
    assert module.select_actual_le(
        {"LE_CORR": 100, "LE_F_MDS": 80, "LE_F_MDS_QC": 0}
    ) == (100.0, "LE_CORR")
    assert module.select_actual_le(
        {"LE_CORR": -9999, "LE_F_MDS": 80, "LE_F_MDS_QC": 1}
    ) == (80.0, "LE_F_MDS")
    assert math.isnan(
        module.select_actual_le(
            {"LE_CORR": -9999, "LE_F_MDS": 80, "LE_F_MDS_QC": 2}
        )[0]
    )


def test_local_standard_timestamp_is_converted_before_solar_matching():
    module = load_module()
    observed = module.fluxnet_local_to_utc("202001011000", -6)
    assert observed == datetime(
        2020,
        1,
        1,
        16,
        0,
        tzinfo=timezone.utc,
    )
    difference = module.solar_time_difference_minutes(
        observed,
        datetime(
            2020,
            1,
            1,
            16,
            8,
            tzinfo=timezone.utc,
        ),
    )
    assert difference == pytest.approx(8.0)


def test_era5_netrad_replaces_fluxnet_netrad_with_provenance():
    module = load_module()
    records = [
        {
            "date": "2020-01-01",
            "netrad_fluxnet": 410.0,
        },
        {
            "date": "2015-01-01",
            "netrad_fluxnet": 390.0,
        },
    ]
    enriched = module.attach_era5_netrad(
        records,
        {"2020-01-01": 425.5},
        required_start=module.date(2015, 8, 1),
        required_end=module.date(2024, 3, 31),
    )
    assert enriched[0]["netrad"] == pytest.approx(425.5)
    assert enriched[0]["netrad_era5"] == pytest.approx(425.5)
    assert enriched[0]["netrad_fluxnet"] == pytest.approx(410.0)
    assert enriched[0]["netrad_source"] == "ERA5_LAND"
    assert math.isnan(enriched[1]["netrad"])
    assert enriched[1]["netrad_source"] == ""


def test_era5_netrad_is_required_within_buffer():
    module = load_module()
    with pytest.raises(ValueError, match="Missing ERA5-Land net radiation"):
        module.attach_era5_netrad(
            [{"date": "2020-01-01", "netrad_fluxnet": 410.0}],
            {},
            required_start=module.date(2015, 8, 1),
            required_end=module.date(2024, 3, 31),
        )
