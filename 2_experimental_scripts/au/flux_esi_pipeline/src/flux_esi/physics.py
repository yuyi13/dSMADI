"""
Script: physics.py
Objective: Implement LE-to-ET and FAO-56 PET equations for tower flux validation.
Author: Yi Yu, OpenAI Codex
Created: 2026-07-05
Last updated: 2026-08-25
Inputs: Latent heat flux, air temperature, radiation, VPD, pressure, and wind speed arrays.
Outputs: ET, PET, radiation conversions, and supporting meteorological terms.
Usage: Import from flux_esi.aggregate and flux_esi.io_ozflux.
Dependencies: numpy
"""

from __future__ import annotations

import math
import re
from typing import Any

import numpy as np


def latent_heat_vaporization_j_kg(ta_c: Any) -> Any:
    """Return latent heat of vaporization in J kg-1 from air temperature in degC."""
    return (2.501 - 0.002361 * np.asarray(ta_c)) * 1_000_000.0


def le_to_et_mm(le_w_m2: Any, ta_c: Any, timestep_seconds: float) -> Any:
    """Convert latent heat flux to water depth for each timestep.

    The equation is ET_i = LE_i * delta_t_i / lambda(Ta_i). Since 1 kg m-2 of
    water is equivalent to 1 mm depth, the result is in mm per timestep.
    """
    le = np.asarray(le_w_m2, dtype=float)
    ta = np.asarray(ta_c, dtype=float)
    latent_heat = latent_heat_vaporization_j_kg(ta)
    with np.errstate(invalid="ignore", divide="ignore"):
        return le * float(timestep_seconds) / latent_heat


def net_radiation_mj_m2_day(mean_w_m2: Any) -> Any:
    """Convert daily-mean W m-2 to MJ m-2 day-1."""
    return np.asarray(mean_w_m2, dtype=float) * 86_400.0 / 1_000_000.0


def saturation_vapor_pressure_kpa(ta_c: Any) -> Any:
    """Return saturation vapor pressure in kPa from air temperature in degC."""
    ta = np.asarray(ta_c, dtype=float)
    return 0.6108 * np.exp((17.27 * ta) / (ta + 237.3))


def slope_saturation_vapor_pressure_curve_kpa_c(ta_c: Any) -> Any:
    """Return FAO-56 delta term in kPa degC-1."""
    es = saturation_vapor_pressure_kpa(ta_c)
    ta = np.asarray(ta_c, dtype=float)
    return 4098.0 * es / np.square(ta + 237.3)


def psychrometric_constant_kpa_c(pressure_kpa: Any) -> Any:
    """Return FAO-56 psychrometric constant in kPa degC-1."""
    return 0.000665 * np.asarray(pressure_kpa, dtype=float)


def fao56_penman_monteith_pet_mm_day(
    rn_mj_m2_day: Any,
    g_mj_m2_day: Any,
    ta_c: Any,
    wind2_m_s: Any,
    vpd_kpa: Any,
    pressure_kpa: Any,
) -> Any:
    """Return daily grass-reference ET0 using the FAO-56 Penman-Monteith equation."""
    rn = np.asarray(rn_mj_m2_day, dtype=float)
    g = np.asarray(g_mj_m2_day, dtype=float)
    ta = np.asarray(ta_c, dtype=float)
    wind2 = np.asarray(wind2_m_s, dtype=float)
    vpd = np.asarray(vpd_kpa, dtype=float)
    pressure = np.asarray(pressure_kpa, dtype=float)

    delta = slope_saturation_vapor_pressure_curve_kpa_c(ta)
    gamma = psychrometric_constant_kpa_c(pressure)
    numerator = (
        0.408 * delta * (rn - g)
        + gamma * (900.0 / (ta + 273.0)) * wind2 * vpd
    )
    denominator = delta + gamma * (1.0 + 0.34 * wind2)
    with np.errstate(invalid="ignore", divide="ignore"):
        pet = numerator / denominator
    return np.maximum(pet, 0.0)


def wind_speed_to_2m(wind_m_s: Any, measurement_height_m: float | None) -> Any:
    """Convert wind speed measured at height z to the FAO-56 2 m height."""
    wind = np.asarray(wind_m_s, dtype=float)
    if measurement_height_m is None or not np.isfinite(measurement_height_m):
        return wind
    if measurement_height_m <= 0.0 or math.isclose(measurement_height_m, 2.0):
        return wind
    denominator = math.log(67.8 * measurement_height_m - 5.42)
    if denominator <= 0.0:
        return wind
    return wind * 4.87 / denominator


def parse_height_m(value: Any) -> float | None:
    """Parse a NetCDF height attribute such as '8m' or '2.9 m'."""
    if value is None:
        return None
    match = re.search(r"[-+]?\d*\.?\d+", str(value))
    if not match:
        return None
    return float(match.group(0))
