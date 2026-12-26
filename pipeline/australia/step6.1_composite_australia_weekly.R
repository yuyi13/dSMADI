#!/usr/bin/env Rscript
# Script: step6.1_composite_australia_weekly.R
# Objective: Calculate weekly median composites of the 5 km SMADI and its condition indices for Australia.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2024-08-18
# Inputs: Daily SMADI (step 5.1) and condition indices (step 4.3).
# Outputs: <store>/1_smadi_aus_10amlocal_5km/{weekly,weekly_logScaling}/ and <store>/1_multi_ci_aus/{rsmci,rtci,vci}/weekly/
# Usage: Rscript pipeline/australia/step6.1_composite_australia_weekly.R
# Dependencies: R packages terra, ncdf4, foreach, doParallel

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

library(terra)
library(foreach)
library(doParallel)

# One worker per week.
cl <- makeCluster(20)
registerDoParallel(cl)

# Input and output folders of the raw index, the index on the logarithmic scale and the three
# condition indices.
path2smadi <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/daily/"
out_smadi  <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/weekly/"
if (!dir.exists(out_smadi)) {
  dir.create(out_smadi, recursive = TRUE)
}

path2smadi_log <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/daily_logScaling/"
out_smadi_log  <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/weekly_logScaling/"
if (!dir.exists(out_smadi_log)) {
  dir.create(out_smadi_log, recursive = TRUE)
}

path2rsmci <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rsmci/daily_5km/"
out_rsmci  <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rsmci/weekly/"
if (!dir.exists(out_rsmci)) {
  dir.create(out_rsmci, recursive = TRUE)
}

path2rtci  <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rtci/daily_5km/"
out_rtci   <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rtci/weekly/"
if (!dir.exists(out_rtci)) {
  dir.create(out_rtci, recursive = TRUE)
}

path2vci   <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/vci/daily_5km/"
out_vci    <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/vci/weekly/"
if (!dir.exists(out_vci)) {
  dir.create(out_vci, recursive = TRUE)
}

# First days of the 418 weeks.
DOI <- seq(as.Date("2016-01-01"), as.Date("2023-12-31"), by = 7)

foreach (k = seq_along(DOI), .packages = c("terra")) %dopar% {
  print(paste0("Processing ", format(DOI[k], "%Y%m%d")))

  week_dates <- format(seq(DOI[k], DOI[k] + 6, by = "day"), "%Y%m%d")

  # Raw index. All composites are the median of the valid days of the week.
  smadi_fl      <- list.files(path2smadi, full.names = TRUE, pattern = paste(week_dates, collapse = "|"))
  smadi_stk     <- rast(smadi_fl)

  smadi_weekly  <- app(smadi_stk, fun = quantile, probs = 0.50, na.rm = TRUE)

  writeCDF(smadi_weekly, filename = paste0(out_smadi, format(DOI[k], "%Y%m%d"), "_SMADI_SMAP+Himawari+MODIS_weekly_5km.nc"),
    varname = "SMADI",
    zname = "time",
    compression = 9, missval = NA, overwrite = TRUE)

  # Index on the logarithmic scale, which is the published one.
  smadi_log_fl  <- list.files(path2smadi_log, full.names = TRUE, pattern = paste(week_dates, collapse = "|"))
  smadi_log_stk <- rast(smadi_log_fl)

  smadi_log_weekly <- app(smadi_log_stk, fun = quantile, probs = 0.50, na.rm = TRUE)

  writeCDF(smadi_log_weekly, filename = paste0(out_smadi_log, format(DOI[k], "%Y%m%d"), "_SMADI_SMAP+Himawari+MODIS_weekly_5km_logScaling.nc"),
    varname = "SMADI",
    zname = "time",
    compression = 9, missval = NA, overwrite = TRUE)

  # Reversed soil moisture condition index.
  rsmci_fl     <- list.files(path2rsmci, full.names = TRUE, pattern = paste(week_dates, collapse = "|"))
  rsmci_stk    <- rast(rsmci_fl)

  rsmci_weekly <- app(rsmci_stk, fun = quantile, probs = 0.50, na.rm = TRUE)

  writeCDF(rsmci_weekly, filename = paste0(out_rsmci, format(DOI[k], "%Y%m%d"), "_rSMCI_SMAP_weekly_5km.nc"),
    varname = "rSMCI",
    zname = "time",
    compression = 9, missval = NA, overwrite = TRUE)

  # Reversed temperature condition index.
  rtci_fl     <- list.files(path2rtci, full.names = TRUE, pattern = paste(week_dates, collapse = "|"))
  rtci_stk    <- rast(rtci_fl)

  rtci_weekly <- app(rtci_stk, fun = quantile, probs = 0.50, na.rm = TRUE)

  writeCDF(rtci_weekly, filename = paste0(out_rtci, format(DOI[k], "%Y%m%d"), "_rTCI_Himawari_weekly_5km.nc"),
    varname = "rTCI",
    zname = "time",
    compression = 9, missval = NA, overwrite = TRUE)

  # Vegetation condition index of the same week, without the lag of 14 days. Its sea pixels are removed
  # with the outline of Australia.
  vci_fl     <- list.files(path2vci, full.names = TRUE, pattern = paste(week_dates, collapse = "|"))
  vci_stk    <- rast(vci_fl)

  vci_weekly <- app(vci_stk, fun = quantile, probs = 0.50, na.rm = TRUE)
  aus_shp    <- vect("/datasets/work/d61-af-soilmoisture/work/AUS_boundaries/AUS_adm/AUS_adm0.shp")
  vci_weekly <- mask(vci_weekly, aus_shp)

  writeCDF(vci_weekly, filename = paste0(out_vci, format(DOI[k], "%Y%m%d"), "_VCI_MODIS_weekly_5km.nc"),
    varname = "VCI",
    zname = "time",
    compression = 9, missval = NA, overwrite = TRUE)
}
