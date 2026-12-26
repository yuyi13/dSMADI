#!/usr/bin/env Rscript
# Script: step4.3_regrid_condition_indices_5km.R
# Objective: Resample the daily condition indices for Australia to the common 0.05 degree grid.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2025-08-17
# Inputs: Daily rSMCI (0.1 degree), rTCI (0.02 degree) and VCI (0.005 degree) of step 4.2.
# Outputs: <store>/1_multi_ci_aus/{rsmci,rtci,vci}/daily_5km/
# Usage: Rscript pipeline/australia/step4.3_regrid_condition_indices_5km.R
# Dependencies: R packages terra, stringr, ncdf4, foreach, doParallel

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

library(terra)
library(foreach)
library(doParallel)

# One worker per day.
cl <- makeCluster(20)
registerDoParallel(cl)

path2rsmci   <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rsmci/daily/"
path2rtci    <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rtci/daily/"
path2vci     <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/vci/daily/"

out_path_rsmci <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rsmci/daily_5km/"
out_path_rtci  <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rtci/daily_5km/"
out_path_vci   <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/vci/daily_5km/"

if (!dir.exists(out_path_rsmci)) {
  dir.create(out_path_rsmci, recursive = TRUE)
}
if (!dir.exists(out_path_rtci)) {
  dir.create(out_path_rtci, recursive = TRUE)
}
if (!dir.exists(out_path_vci)) {
  dir.create(out_path_vci, recursive = TRUE)
}

DOI <- seq(as.Date("2016-01-01"), as.Date("2024-01-14"), by = "day")

foreach (k = seq_along(DOI), .packages = c("terra", "stringr", "ncdf4")) %dopar% {
  # Common grid of the 5 km index.
  aus_5km   <- rast(ext(112, 154, -45, -10), res = 0.05, crs = "EPSG:4326")
  aus_5km[] <- NA

  rsmci_file <- paste0(path2rsmci, format(DOI[k], "%Y%m%d_rSMCI_SMAP_daily_10km.tif"))
  rtci_file  <- paste0(path2rtci, format(DOI[k], "%Y%m%d_rTCI_Himawari_daily_2km.tif"))
  vci_file   <- paste0(path2vci, format(DOI[k], "%Y%m%d_VCI_MODIS_daily_500m.tif"))

  print(paste0("Processing: ", DOI[k]))

  # Each 5 km cell takes the value of the source pixel at its centre. An empty map keeps the series
  # complete when a file is missing.
  if (file.exists(rsmci_file)) {
    rsmci     <- rast(rsmci_file)
    rsmci_5km <- project(rsmci, aus_5km, method = "near")
  } else {
    rsmci_5km <- aus_5km
  }

  if (file.exists(rtci_file)) {
    rtci     <- rast(rtci_file)
    rtci_5km <- project(rtci, aus_5km, method = "near")
  } else {
    rtci_5km <- aus_5km
  }

  if (file.exists(vci_file)) {
    vci     <- rast(vci_file)
    vci_5km <- project(vci, aus_5km, method = "near")
  } else {
    vci_5km <- aus_5km
  }

  writeRaster(rsmci_5km, filename = paste0(out_path_rsmci, format(DOI[k], "%Y%m%d_rSMCI_SMAP_daily_5km.tif")), overwrite = TRUE)
  writeRaster(rtci_5km, filename = paste0(out_path_rtci, format(DOI[k], "%Y%m%d_rTCI_Himawari_daily_5km.tif")), overwrite = TRUE)
  writeRaster(vci_5km, filename = paste0(out_path_vci, format(DOI[k], "%Y%m%d_VCI_MODIS_daily_5km.tif")), overwrite = TRUE)
}
