#!/usr/bin/env python3
"""
Script: test_matching.py
Objective: Validate Australian dSMADI workflow behaviour covered by test_matching.py.
Author: Yi Yu
Created: 2026-07-05
Last updated: 2026-08-25
Inputs: Workflow functions and synthetic or external test fixtures.
Outputs: Test assertions and process exit status.
Usage: pytest -q 2_experimental_scripts/au/flux_esi_pipeline/tests/test_matching.py
Dependencies: Python packages and external tools documented in the script body.
"""

# Unit tests for matching tower stress metrics to existing dSMADI extracts.

from __future__ import annotations

import math

import pandas as pd

from flux_esi.matching import compute_ci_smadi, join_dsmadi


def test_compute_ci_smadi_uses_forward_vci_lag_and_caps_values() -> None:
    ci = pd.DataFrame(
        {
            "rsmci": [0.5, 0.5, 0.5, 0.5],
            "rtci": [0.5, 0.5, 0.5, 0.5],
            "vci_ub": [0.5, 0.25, 0.1, 0.01],
        }
    )

    values = compute_ci_smadi(ci, lag_days=2)
    assert math.isclose(values.iloc[0], 2.5)
    assert math.isclose(values.iloc[1], 5.0)
    assert values.iloc[2:].isna().all()


def test_join_dsmadi_matches_on_site_and_date() -> None:
    tower = pd.DataFrame(
        {
            "site_name": ["Yanco", "Yanco"],
            "date": pd.to_datetime(["2020-01-01", "2020-01-02"]),
            "esi_raw": [0.3, 0.4],
        }
    )
    dsmadi = {
        "Yanco": pd.DataFrame(
            {
                "time_utc": ["2020-01-02 00:00", "2020-01-03 00:00"],
                "smadi_5km": [0.7, 0.8],
                "smadi_100m": [0.6, 0.9],
            }
        )
    }

    matched = join_dsmadi(tower, dsmadi)
    assert len(matched) == 1
    assert matched.iloc[0]["date"] == pd.Timestamp("2020-01-02")
    assert matched.iloc[0]["smadi_5km"] == 0.7
