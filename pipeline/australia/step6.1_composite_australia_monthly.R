#!/usr/bin/env Rscript
# Script: step6.1_composite_australia_monthly.R
# Objective: Calculate monthly median composites of the 5 km SMADI and its condition indices for Australia.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2025-08-18
# Inputs: Daily SMADI (step 5.1) and condition indices (step 4.3).
# Outputs: <store>/1_smadi_aus_10amlocal_5km/{monthly,monthly_logScaling}/ and <store>/1_multi_ci_aus/{rsmci,rtci,vci}/monthly/
# Usage: Rscript pipeline/australia/step6.1_composite_australia_monthly.R
# Dependencies: R packages terra, ncdf4, foreach, doParallel

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

library(terra)
library(foreach)
library(doParallel)

# One worker per month.
cl <- makeCluster(20)
registerDoParallel(cl)

# Input and output folders of the raw index, the index on the logarithmic scale and the three
# condition indices.
path2smadi <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/daily/"
out_smadi  <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/monthly/"

path2smadi_log <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/daily_logScaling/"
out_smadi_log  <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/monthly_logScaling/"

path2rsmci <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rsmci/daily_5km/"
out_rsmci  <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rsmci/monthly/"

path2rtci  <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rtci/daily_5km/"
out_rtci   <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rtci/monthly/"

path2vci    <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/vci/daily_5km/"
out_vci_lag <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/vci/monthly/"

if (!dir.exists(out_smadi)) {
  dir.create(out_smadi, recursive = TRUE)
}
if (!dir.exists(out_smadi_log)) {
  dir.create(out_smadi_log, recursive = TRUE)
}
if (!dir.exists(out_rsmci)) {
  dir.create(out_rsmci, recursive = TRUE)
}
if (!dir.exists(out_rtci)) {
  dir.create(out_rtci, recursive = TRUE)
}
if (!dir.exists(out_vci_lag)) {
  dir.create(out_vci_lag, recursive = TRUE)
}

# First days of the 96 months.
DOI <- seq(as.Date("2016-01-01"), as.Date("2023-12-31"), by = "month")

foreach (k = seq_along(DOI), .packages = c("terra")) %dopar% {
  print(paste0("Processing ", format(DOI[k], "%Y%m")))

  # Raw index. All composites are the median of the valid days of the month.
  smadi_fl      <- list.files(path2smadi, full.names = TRUE, pattern = (format(DOI[k], "%Y%m")))
  smadi_stk     <- rast(smadi_fl)

  smadi_monthly <- app(smadi_stk, fun = quantile, probs = 0.50, na.rm = TRUE)

  writeCDF(smadi_monthly, filename = paste0(out_smadi, format(DOI[k], "%Y%m%d"), "_SMADI_SMAP+Himawari+MODIS_monthly_5km.nc"),
    varname = "SMADI", longname = "Soil Moisture Agricultural Drought Index",
    zname = "time",
    compression = 9, missval = NA, overwrite = TRUE)

  # Index on the logarithmic scale, which is the published one.
  smadi_log_fl  <- list.files(path2smadi_log, full.names = TRUE, pattern = (format(DOI[k], "%Y%m")))
  smadi_log_stk <- rast(smadi_log_fl)

  smadi_log_monthly <- app(smadi_log_stk, fun = quantile, probs = 0.50, na.rm = TRUE)

  writeCDF(smadi_log_monthly, filename = paste0(out_smadi_log, format(DOI[k], "%Y%m%d"), "_SMADI_SMAP+Himawari+MODIS_monthly_5km_logScaling.nc"),
    varname = "SMADI", longname = "Soil Moisture Agricultural Drought Index (log-scaled)",
    zname = "time",
    compression = 9, missval = NA, overwrite = TRUE)

  # Reversed soil moisture condition index.
  rsmci_fl      <- list.files(path2rsmci, full.names = TRUE, pattern = (format(DOI[k], "%Y%m")))
  rsmci_stk     <- rast(rsmci_fl)

  rsmci_monthly <- app(rsmci_stk, fun = quantile, probs = 0.50, na.rm = TRUE)

  writeCDF(rsmci_monthly, filename = paste0(out_rsmci, format(DOI[k], "%Y%m%d"), "_rSMCI_SMAP_monthly_5km.nc"),
    varname = "rSMCI",
    zname = "time",
    compression = 9, missval = NA, overwrite = TRUE)

  # Reversed temperature condition index.
  rtci_fl      <- list.files(path2rtci, full.names = TRUE, pattern = (format(DOI[k], "%Y%m")))
  rtci_stk     <- rast(rtci_fl)

  rtci_monthly <- app(rtci_stk, fun = quantile, probs = 0.50, na.rm = TRUE)

  writeCDF(rtci_monthly, filename = paste0(out_rtci, format(DOI[k], "%Y%m%d"), "_rTCI_Himawari_monthly_5km.nc"),
    varname = "rTCI",
    zname = "time",
    compression = 9, missval = NA, overwrite = TRUE)

  # Vegetation condition index with the lag of 14 days that the index uses: for every day of the month
  # the map of 14 days later.
  vci_fl         <- list.files(path2vci, pattern = (format(DOI[k], "%Y%m")))
  lagged_dates   <- as.Date(substr(vci_fl, 1, 8), format = "%Y%m%d") + 14
  vci_lag_fl     <- paste0(path2vci, format(lagged_dates, "%Y%m%d"), "_VCI_MODIS_daily_5km.tif")

  vci_lag_stk    <- rast(vci_lag_fl)

  vci_lag_monthly <- app(vci_lag_stk, fun = quantile, probs = 0.50, na.rm = TRUE)

  writeCDF(vci_lag_monthly, filename = paste0(out_vci_lag, format(DOI[k], "%Y%m%d"), "_VCI_lag_MODIS_monthly_5km.nc"),
    varname = "VCI_lag",
    zname = "time",
    compression = 9, missval = NA, overwrite = TRUE)
}
