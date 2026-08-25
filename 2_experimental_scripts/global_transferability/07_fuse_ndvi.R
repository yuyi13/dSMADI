#!/usr/bin/env Rscript
# Script: 07_fuse_ndvi.R
# Objective: Stop obsolete R fusion runs and direct users to the maintained Python NDVI fusion entry point.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-06-20
# Last updated: 2026-08-25
# Inputs: Any command-line arguments supplied to the retired R entry point.
# Outputs: A migration error message; no fusion products.
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/07_fuse_ndvi.R
# Dependencies: Base R

stop(
  paste(
    "07_fuse_ndvi.R is retired.",
    "Run 06_gapfill_fusion_inputs.py for landsat_ndvi and the selected",
    "moderate NDVI series, then run 07_fuse.py --target ndvi."
  ),
  call. = FALSE
)
