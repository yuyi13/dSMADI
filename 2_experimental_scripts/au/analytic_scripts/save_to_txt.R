#!/usr/bin/env Rscript
# Script: save_to_txt.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by save_to_txt.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/save_to_txt.R
# Dependencies: R packages and external tools documented in the script body.
# mswep_gleam
fileConn = file('/datasets/work/d61-af-soilmoisture/work/users/yu/mswep_gleam_list.txt')
writeLines(paste0('https://dap.ceda.ac.uk/badc/hydro-jules/data/Global_drought_indices/MSWEP_GLEAM/spei', 10:48, '.nc'), fileConn, sep = '\n')
close(fileConn)

# chirps_gleam
fileConn = file('/datasets/work/d61-af-soilmoisture/work/users/yu/chirps_gleam_list.txt')
writeLines(paste0('https://dap.ceda.ac.uk/badc/hydro-jules/data/CHIRP-GLEAMS-amendment-2024/CHIRPS_GLEAM/spei', 10:48, '.nc'), fileConn, sep = '\n')
close(fileConn)
