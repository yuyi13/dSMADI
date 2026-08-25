#!/usr/bin/env Rscript
# Script: 0_multisubmit.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 0_multisubmit.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/0_multisubmit.R
# Dependencies: R packages and external tools documented in the script body.

for (k in 1:12) {
    print(k)
	system(paste0("sbatch 0_jobSubmit.q ", k))
}
