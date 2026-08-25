#!/usr/bin/env python3
"""
Script: test_wave2_orchestration.py
Objective: Verify scheduler-safe fusion-year, SMADI-input, and SMADI array mappings without running scientific workloads.
Author: Yi Yu, OpenAI Codex
Created: 2026-07-27
Last updated: 2026-08-25
Inputs: Wave 2 and SMADI-restart PBS array wrappers plus mapping environment variables.
Outputs: Pytest assertions.
Usage: pytest -q /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/tests/test_wave2_orchestration.py
Dependencies: pytest, Bash, Python standard library
"""

import os
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parents[1]


def run_mapping(script: str, **variables: str) -> str:
    """Execute one wrapper in mapping-only mode."""
    environment = os.environ | {
        "PRINT_MAPPING": "true",
        **variables,
    }
    result = subprocess.run(
        ["bash", str(ROOT / "pbs" / script)],
        check=True,
        capture_output=True,
        text=True,
        env=environment,
    )
    return result.stdout


def test_fusion_array_maps_edge_years_and_cases():
    first = run_mapping(
        "fusion_year_array.pbs",
        PBS_ARRAY_INDEX="1",
        FUSION_YEAR="2015",
    )
    assert "SITE_ID=CH-Oe2" in first
    assert "TARGET=lst" in first
    assert "START_DATE=2015-08-01" in first
    assert "END_DATE=2015-12-31" in first

    middle = run_mapping(
        "fusion_year_array.pbs",
        PBS_ARRAY_INDEX="5",
        FUSION_YEAR="2020",
    )
    assert "SITE_ID=US-Mo3" in middle
    assert "TARGET=ndvi" in middle
    assert "NDVI_SOURCE=modis" in middle

    last = run_mapping(
        "fusion_year_array.pbs",
        PBS_ARRAY_INDEX="9",
        FUSION_YEAR="2024",
    )
    assert "SITE_ID=CN-Dmn" in last
    assert "NDVI_SOURCE=viirs" in last
    assert "START_DATE=2024-01-01" in last
    assert "END_DATE=2024-03-31" in last


def test_smadi_array_maps_all_source_blocks():
    first = run_mapping(
        "smadi_array.pbs",
        PBS_ARRAY_INDEX="1",
    )
    assert "SITE_ID=CH-Oe2" in first
    assert "NDVI_SOURCE=modis" in first

    last = run_mapping(
        "smadi_array.pbs",
        PBS_ARRAY_INDEX="6",
    )
    assert "SITE_ID=CN-Dmn" in last
    assert "NDVI_SOURCE=viirs" in last


def test_smadi_input_array_maps_all_series_blocks():
    first = run_mapping(
        "smadi_inputs_array.pbs",
        PBS_ARRAY_INDEX="1",
    )
    assert "SITE_ID=CH-Oe2" in first
    assert "SERIES=modis_lst" in first
    assert "TARGET_RESOLUTION=0.05" in first

    last = run_mapping(
        "smadi_inputs_array.pbs",
        PBS_ARRAY_INDEX="9",
    )
    assert "SITE_ID=CN-Dmn" in last
    assert "SERIES=viirs_ndvi" in last
