#!/usr/bin/env python3
"""
Script: test_era5_netrad.py
Objective: Verify ERA5-Land interval alignment, unit conversion, and daily table validation.
Author: Yi Yu, OpenAI Codex
Created: 2026-07-26
Last updated: 2026-08-25
Inputs: Synthetic UTC timestamps and ERA5-Land radiation values.
Outputs: Pytest assertions.
Usage: pytest -q /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/tests/test_era5_netrad.py
Dependencies: pytest, earthengine-api
"""

from datetime import date, datetime, timezone
import importlib.util
from pathlib import Path
import sys

import pytest


ROOT = Path(__file__).resolve().parents[1]


def load_module():
    spec = importlib.util.spec_from_file_location(
        "download_era5_netrad",
        ROOT / "02_download_era5_netrad.py",
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["download_era5_netrad"] = module
    spec.loader.exec_module(module)
    return module


def test_interval_end_uses_hour_containing_local_solar_target():
    module = load_module()
    target = datetime(
        2020,
        1,
        1,
        9,
        29,
        12,
        tzinfo=timezone.utc,
    )
    assert module.era5_interval_end_utc(target) == datetime(
        2020,
        1,
        1,
        10,
        0,
        tzinfo=timezone.utc,
    )
    exact = datetime(2020, 1, 1, 10, 0, tzinfo=timezone.utc)
    assert module.era5_interval_end_utc(exact) == exact


def test_accumulated_radiation_is_converted_to_mean_flux():
    module = load_module()
    assert module.net_radiation_w_m2(
        solar_j_m2=2_401_800.0,
        thermal_j_m2=-408_681.0,
    ) == pytest.approx(553.6441666667)


def test_daily_table_validation_requires_exact_dates(tmp_path):
    module = load_module()
    path = tmp_path / "era5.csv"
    rows = [
        module.table_row(
            site_id="CH-Oe2",
            day=date(2020, 1, 1),
            target=datetime(
                2020,
                1,
                1,
                9,
                29,
                tzinfo=timezone.utc,
            ),
            interval_end=datetime(
                2020,
                1,
                1,
                10,
                0,
                tzinfo=timezone.utc,
            ),
            solar_j_m2=2_401_800.0,
            thermal_j_m2=-408_681.0,
        )
    ]
    module.atomic_write_csv(rows, path, module.DATA_FIELDS)
    assert module.validate_daily_table(
        path,
        {date(2020, 1, 1)},
    ) == (True, "ok")
    assert module.validate_daily_table(
        path,
        {date(2020, 1, 1), date(2020, 1, 2)},
    ) == (False, "date_coverage")
