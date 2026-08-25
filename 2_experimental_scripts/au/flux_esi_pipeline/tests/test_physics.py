#!/usr/bin/env python3
"""
Script: test_physics.py
Objective: Validate Australian dSMADI workflow behaviour covered by test_physics.py.
Author: Yi Yu
Created: 2026-07-05
Last updated: 2026-08-25
Inputs: Workflow functions and synthetic or external test fixtures.
Outputs: Test assertions and process exit status.
Usage: pytest -q 2_experimental_scripts/au/flux_esi_pipeline/tests/test_physics.py
Dependencies: Python packages and external tools documented in the script body.
"""

# Unit tests for flux-to-water and FAO-56 physics helpers.

from __future__ import annotations

import math

import numpy as np

from flux_esi.physics import (
    fao56_penman_monteith_pet_mm_day,
    latent_heat_vaporization_j_kg,
    le_to_et_mm,
    net_radiation_mj_m2_day,
)


def test_le_to_et_uses_temperature_dependent_latent_heat() -> None:
    latent_heat = latent_heat_vaporization_j_kg(20.0)
    assert math.isclose(latent_heat, 2_453_780.0, rel_tol=1e-6)

    et_mm = le_to_et_mm(np.array([100.0, 100.0]), np.array([20.0, 20.0]), 1800.0)
    expected = 2.0 * 100.0 * 1800.0 / latent_heat
    assert math.isclose(float(np.sum(et_mm)), expected, rel_tol=1e-12)


def test_daily_net_radiation_converts_watts_to_mj() -> None:
    assert math.isclose(net_radiation_mj_m2_day(100.0), 8.64)


def test_fao56_pet_returns_reasonable_daily_reference_et() -> None:
    pet = fao56_penman_monteith_pet_mm_day(
        rn_mj_m2_day=12.0,
        g_mj_m2_day=0.0,
        ta_c=25.0,
        wind2_m_s=2.0,
        vpd_kpa=1.5,
        pressure_kpa=101.3,
    )

    assert 4.0 < pet < 6.5
