#!/usr/bin/env python3
"""
Script: test_io_fluxnet.py
Objective: Check the choice of FLUXNET variables by quality flag and the conversion of vapour pressure deficit.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-08-23
Last updated: 2026-08-25
Inputs: Synthetic values.
Outputs: Test results.
Usage: python -m pytest pipeline/fluxnet/tests/test_io_fluxnet.py
Dependencies: numpy, pandas, pytest
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from flux_esi.io_fluxnet import _prefer, _vpd_hpa_to_kpa


def test_prefer_applies_qc_to_primary_and_fallback_values() -> None:
    frame = pd.DataFrame(
        {
            "primary": [1.0, 2.0, np.nan],
            "primary_qc": [0, 2, 0],
            "fallback": [10.0, 20.0, 30.0],
            "fallback_qc": [0, 0, 2],
        }
    )

    values = _prefer(
        frame,
        "primary",
        "fallback",
        qc="primary_qc",
        fallback_qc="fallback_qc",
    )

    assert values.iloc[0] == 1.0
    assert values.iloc[1] == 20.0
    assert np.isnan(values.iloc[2])


def test_fluxnet_vpd_hpa_is_always_converted_to_kpa() -> None:
    values = pd.Series([1.0, 10.0, 25.0, np.nan])

    converted = _vpd_hpa_to_kpa(values)

    assert converted.iloc[0] == 0.1
    assert converted.iloc[1] == 1.0
    assert converted.iloc[2] == 2.5
    assert np.isnan(converted.iloc[3])
