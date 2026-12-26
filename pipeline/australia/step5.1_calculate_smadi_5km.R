#!/usr/bin/env Rscript
# Script: step5.1_calculate_smadi_5km.R
# Objective: Calculate the daily 5 km SMADI for Australia, raw and on the logarithmic scale.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2025-08-17
# Inputs: Daily condition indices on the 0.05 degree grid (step 4.3).
# Outputs: <store>/1_smadi_aus_10amlocal_5km/{daily,daily_logScaling}/
# Usage: Rscript pipeline/australia/step5.1_calculate_smadi_5km.R
# Dependencies: R packages terra, ncdf4, foreach, doParallel

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

library(terra)
library(foreach)
library(doParallel)

# One worker per day.
cl <- makeCluster(20)
registerDoParallel(cl)

path2ci        <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/"
out_path_daily <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/daily/"
out_path_log   <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/daily_logScaling/"

if (!dir.exists(out_path_daily)) {
  dir.create(out_path_daily, recursive = TRUE)
}
if (!dir.exists(out_path_log)) {
  dir.create(out_path_log, recursive = TRUE)
}

DOI <- seq(as.Date("2016-01-01"), as.Date("2024-01-14"), by = "day")

foreach (k = seq_along(DOI), .packages = c("terra")) %dopar% {
  print(paste0("Processing date: ", format(DOI[k], "%Y-%m-%d")))

  # Common grid, also used as an empty map when an input is missing.
  aus_5km   <- rast(ext(112, 154, -45, -10), res = 0.05, crs = "EPSG:4326")
  aus_5km[] <- NA

  # Reversed soil moisture condition index of the day.
  rsmci_file <- paste0(path2ci, "rsmci/daily_5km/", format(DOI[k], "%Y%m%d"), "_rSMCI_SMAP_daily_5km.tif")
  if (file.exists(rsmci_file)) {
    rsmci <- rast(rsmci_file)
  } else {
    rsmci <- aus_5km
  }

  # Reversed temperature condition index of the day.
  rtci_file <- paste0(path2ci, "rtci/daily_5km/", format(DOI[k], "%Y%m%d"), "_rTCI_Himawari_daily_5km.tif")
  if (file.exists(rtci_file)) {
    rtci <- rast(rtci_file)
  } else {
    rtci <- aus_5km
  }

  # Vegetation responds to drought with a delay, so the index uses the VCI of 14 days later. For the
  # last 14 days of the period DOI[k + 14] is missing and the index is empty.
  vci_file <- paste0(path2ci, "vci/daily_5km/", format(DOI[k + 14], "%Y%m%d"), "_VCI_MODIS_daily_5km.tif")
  if (file.exists(vci_file)) {
    vci_lag <- rast(vci_file)
  } else {
    vci_lag <- aus_5km
  }

  # The ratio is strongly skewed; the logarithm with base 40 puts it on a scale from 0 to 1, because
  # the limits of the condition indices keep the ratio below 39.
  smadi     <- rsmci * rtci / vci_lag
  smadi_log <- log(smadi + 1, base = 40)

  writeCDF(smadi, filename = paste0(out_path_daily, format(DOI[k], "%Y%m%d"), "_SMADI_SMAP+Himawari+MODIS_daily_5km.nc"),
    varname = "SMADI", longname = "Soil Moisture Agricultural Drought Index",
    zname = "time",
    atts = c("source=SMAP L2, Himawari 8/9 LST and MCD43A4 NDVI"),
    compression = 9, missval = NA, overwrite = TRUE)

  writeCDF(smadi_log, filename = paste0(out_path_log, format(DOI[k], "%Y%m%d"), "_SMADI_SMAP+Himawari+MODIS_daily_5km_logScaling.nc"),
    varname = "SMADI", longname = "Soil Moisture Agricultural Drought Index",
    zname = "time",
    atts = c("source=SMAP L2, Himawari 8/9 LST and MCD43A4 NDVI, scaled using a logarithmic function with base 40"),
    compression = 9, missval = NA, overwrite = TRUE)
}
