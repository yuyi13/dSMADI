#!/usr/bin/env python3
"""
Script: conftest.py
Objective: Make the package flux_esi importable and write synthetic FLUXNET archives for the tests.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-07-05
Last updated: 2026-12-25
Inputs: None.
Outputs: Shared fixtures of pytest.
Usage: Loaded by pytest.
Dependencies: numpy, pandas, pytest
"""

from __future__ import annotations

import importlib.util
from pathlib import Path
import sys
import zipfile

import numpy as np
import pandas as pd
import pytest


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"

if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))


@pytest.fixture(scope="session")
def download_step():
    """Load step 1.1 as a module without running it."""
    spec = importlib.util.spec_from_file_location(
        "download_fluxnet",
        ROOT / "step1.1_download_fluxnet.py",
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def half_hourly_table(days: int = 3) -> pd.DataFrame:
    """Build constant records whose daily AET and PET are easy to calculate by hand."""
    start = pd.date_range("2020-06-01", periods=48 * days, freq="30min")
    constants = {
        "LE_F_MDS": 100.0,
        "LE_F_MDS_QC": 0,
        "LE_CORR": 110.0,
        "H_F_MDS": 50.0,
        "H_F_MDS_QC": 0,
        "G_F_MDS": 10.0,
        "G_F_MDS_QC": 0,
        "NETRAD": 160.0,
        "TA_F": 20.0,
        "TA_F_QC": 0,
        "VPD_F": 10.0,
        "VPD_F_QC": 0,
        "PA_F": 100.0,
        "PA_F_QC": 0,
        "WS_F": 2.0,
        "WS_F_QC": 0,
        "LW_IN_F": 330.0,
        "LW_IN_F_QC": 0,
        "LW_OUT": 420.0,
        "SWC_F_MDS_1": 20.0,
    }
    table = pd.DataFrame(
        {
            "TIMESTAMP_START": start.strftime("%Y%m%d%H%M"),
            "TIMESTAMP_END": (start + pd.Timedelta(minutes=30)).strftime("%Y%m%d%H%M"),
        }
    )
    return table.assign(**constants)


@pytest.fixture
def write_archive():
    """Return a function that writes one FLUXNET archive with the given table."""

    def write(
        folder: Path,
        site_id: str = "US-Mo3",
        table: pd.DataFrame | None = None,
        resolution: str | None = "HH",
        license_file: bool = True,
    ) -> Path:
        table = half_hourly_table() if table is None else table
        folder.mkdir(parents=True, exist_ok=True)
        path = folder / f"AMF_{site_id}_FLUXNET_2016-2023_v1.3_r1.zip"
        with zipfile.ZipFile(path, "w") as bundle:
            if license_file:
                bundle.writestr("DATA_POLICY_LICENSE_AND_INSTRUCTIONS.txt", "CC-BY-4.0")
            bundle.writestr(
                f"AMF_{site_id}_FLUXNET_FLUXMET_DD_2016-2023_v1.3_r1.csv",
                "TIMESTAMP\n",
            )
            if resolution is not None:
                bundle.writestr(
                    f"AMF_{site_id}_FLUXNET_FLUXMET_{resolution}_2016-2023_v1.3_r1.csv",
                    table.replace({np.nan: -9999}).to_csv(index=False),
                )
        return path

    return write
