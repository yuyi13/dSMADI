#!/usr/bin/env python3
"""
Script: test_aggregate.py
Objective: Validate Australian dSMADI workflow behaviour covered by test_aggregate.py.
Author: Yi Yu
Created: 2026-07-05
Last updated: 2026-08-25
Inputs: Workflow functions and synthetic or external test fixtures.
Outputs: Test assertions and process exit status.
Usage: pytest -q 2_experimental_scripts/au/flux_esi_pipeline/tests/test_aggregate.py
Dependencies: Python packages and external tools documented in the script body.
"""

# Unit tests for daily and rolling tower ET/PET aggregation.

from __future__ import annotations

import math

import numpy as np
import pandas as pd

from flux_esi.aggregate import aggregate_daily, aggregate_windows
from flux_esi.physics import latent_heat_vaporization_j_kg


def make_half_hourly_two_day_frame() -> pd.DataFrame:
    timestamps = pd.date_range("2020-01-01", periods=96, freq="30min")
    return pd.DataFrame(
        {
            "site_id": "TEST",
            "timestamp": timestamps,
            "le_w_m2": 100.0,
            "h_w_m2": 40.0,
            "rn_w_m2": 130.0,
            "g_w_m2": 10.0,
            "ta_c": 20.0,
            "vpd_kpa": 1.0,
            "pressure_kpa": 101.3,
            "wind_m_s": 2.0,
        }
    )


def test_aggregate_daily_sums_le_energy_to_et_mm() -> None:
    daily = aggregate_daily(make_half_hourly_two_day_frame(), min_valid_fraction=0.8)

    expected_et = 100.0 * 86_400.0 / latent_heat_vaporization_j_kg(20.0)
    assert len(daily) == 2
    assert math.isclose(daily.loc[0, "aet_mm"], expected_et, rel_tol=1e-10)
    assert daily.loc[0, "pet_mm"] > daily.loc[0, "aet_mm"]
    assert daily.loc[0, "esi_raw"] == daily.loc[0, "aet_mm"] / daily.loc[0, "pet_mm"]


def test_window_aggregation_uses_ratio_of_sums_not_mean_of_ratios() -> None:
    daily = pd.DataFrame(
        {
            "site_id": ["TEST"] * 3,
            "date": pd.to_datetime(["2020-01-01", "2020-01-02", "2020-01-03"]),
            "aet_mm": [1.0, 3.0, 2.0],
            "pet_mm": [2.0, 3.0, 4.0],
            "aet_mm_ebc": [1.2, 2.4, 1.5],
            "pet_valid_fraction": [1.0, 1.0, 1.0],
            "aet_valid_fraction": [1.0, 1.0, 1.0],
        }
    )

    windows = aggregate_windows(daily, window_days=(2,), min_valid_fraction=0.8)
    second_day = windows.loc[windows["date"] == pd.Timestamp("2020-01-02")].iloc[0]

    assert second_day["window_days"] == 2
    assert math.isclose(second_day["esi_raw"], 4.0 / 5.0)
    assert math.isclose(second_day["esi_raw_ebc"], 3.6 / 5.0)
