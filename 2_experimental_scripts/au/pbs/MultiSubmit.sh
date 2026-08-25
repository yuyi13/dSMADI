#!/usr/bin/env bash
# Script: MultiSubmit.sh
# Objective: Coordinate the Australian dSMADI Gadi task defined by MultiSubmit.sh.
# Author: Yi Yu
# Created: 2026-06-20
# Last updated: 2026-08-25
# Inputs: PBS environment variables and external project data.
# Outputs: Scheduler logs and derived products documented in the script body.
# Usage: bash 2_experimental_scripts/au/pbs/MultiSubmit.sh
# Requirements: Bash and external tools documented in the script body.

for site_index in 1 2 3 4 5 6 7 8 9 10 11 12; do
  qsub -v "SITE_INDEX=${site_index}" \
    /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/pbs/download_viirs_ndvi_nbar.pbs
done
