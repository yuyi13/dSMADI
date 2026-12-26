#!/usr/bin/env Rscript
# Script: step6.2_composite_dsmadi_monthly.R
# Objective: Calculate monthly median composites of the 100 m dSMADI for the 12 tiles.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2025-08-18
# Inputs: Daily dSMADI (step 5.3).
# Outputs: <store>/4_smadi_local_logScaling/S-GRAFS/monthly/ubestarfm/<site>/SMADI_ubESTARFM_monthly_100m_<yyyymm>.nc
# Usage: Rscript pipeline/australia/step6.2_composite_dsmadi_monthly.R
# Dependencies: R packages terra, ncdf4, foreach, doParallel

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

library(terra)
library(foreach)
library(doParallel)

# One worker per tile.
cl <- makeCluster(12)
registerDoParallel(cl)

# The site table gives the name, extent and Landsat path and row of the 12 tiles.
site_df <- read.csv("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv")

path2smadi <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_local_logScaling/S-GRAFS/daily/ubestarfm/"
out_path   <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_local_logScaling/S-GRAFS/monthly/ubestarfm/"

# First days of the 96 months.
DOI <- seq(as.Date("2016-01-01"), as.Date("2023-12-31"), by = "month")

foreach (i = seq_len(nrow(site_df)), .packages = c("terra", "ncdf4")) %dopar% {
  site_df <- read.csv("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv")

  sitename <- site_df$sitename[i]
  output   <- paste0(out_path, sitename, "/")
  if (!dir.exists(output)) {
    dir.create(output, recursive = TRUE)
  }

  for (k in seq_along(DOI)) {
    print(paste0("Processing ", format(DOI[k], "%Y%m")))

    # Median of the valid days of the month.
    smadi_fl      <- list.files(paste0(path2smadi, sitename), full.names = TRUE, pattern = (format(DOI[k], "%Y%m")))
    smadi_stk     <- rast(smadi_fl)
    smadi_monthly <- app(smadi_stk, fun = quantile, probs = 0.50, na.rm = TRUE)

    writeCDF(smadi_monthly, filename = paste0(output, format(DOI[k], "SMADI_ubESTARFM_monthly_100m_%Y%m.nc")),
      varname = "SMADI", longname = "Soil Moisture Agricultural Drought Index",
      zname = "time",
      compression = 9, missval = NA, overwrite = TRUE)
  }
}
