#!/usr/bin/env Rscript
# Script: step6.1_composite_tiles_weekly.R
# Objective: Calculate weekly median composites of the 100 m dSMADI and its condition indices for one tile.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2024-07-25
# Inputs: Daily dSMADI (step 5.3) and condition indices (step 4.2).
# Outputs: <store>/4_smadi_local_logScaling/S-GRAFS/weekly/ubestarfm/<site>/ and <store>/4_multi_ci_local/<site>/{rsmci_grafs,rtci,vci_ub}/weekly/
# Usage: Rscript pipeline/australia/step6.1_composite_tiles_weekly.R <site number 1-12>
# Dependencies: R packages terra, stringr, ncdf4, foreach, doParallel

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

library(terra)
library(stringr)
library(foreach)
library(doParallel)

# One worker per week.
cl <- makeCluster(16)
registerDoParallel(cl)

path2smadi <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_local_logScaling/"
path2ci    <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/4_multi_ci_local/"

# First days of the 418 weeks.
DOI <- seq(as.Date("2016-01-01"), as.Date("2023-12-31"), by = 7)

# The command line gives the site number, so that the 12 tiles can run as separate jobs.
args <- commandArgs(trailingOnly = TRUE)
i    <- as.numeric(args[1])

# The site table gives the name, extent and Landsat path and row of the 12 tiles.
site_df  <- read.csv("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv")
sitename <- site_df$sitename[i]
print(paste0("Processing site: ", sitename))

# Output folders of the index and of the three condition indices.
if (!dir.exists(paste0(path2smadi, "S-GRAFS/weekly/ubestarfm/", sitename))) {
  dir.create(paste0(path2smadi, "S-GRAFS/weekly/ubestarfm/", sitename), recursive = TRUE)
}

path2ci_site <- paste0(path2ci, sitename, "/")

if (!dir.exists(paste0(path2ci_site, "rsmci_grafs/weekly"))) {
  dir.create(paste0(path2ci_site, "rsmci_grafs/weekly"), recursive = TRUE)
}
if (!dir.exists(paste0(path2ci_site, "rtci/weekly"))) {
  dir.create(paste0(path2ci_site, "rtci/weekly"), recursive = TRUE)
}
if (!dir.exists(paste0(path2ci_site, "vci_ub/weekly"))) {
  dir.create(paste0(path2ci_site, "vci_ub/weekly"), recursive = TRUE)
}

foreach (k = seq_along(DOI), .packages = c("terra", "ncdf4", "stringr")) %dopar% {
  # Empty map for weeks without data.
  roi_100m   <- rast(ext(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i]), res = 0.001, crs = "EPSG:4326")
  roi_100m[] <- NA

  # The seven days of the week.
  week_dates <- format(seq(DOI[k], DOI[k] + 6, by = "day"), "%Y%m%d")

  # Index: the median of the valid days of the week.
  smadi_fl     <- list.files(paste0(path2smadi, "S-GRAFS/daily/ubestarfm/", sitename), full.names = TRUE, pattern = paste(week_dates, collapse = "|"))
  smadi_stk    <- rast(smadi_fl)
  smadi_weekly <- app(smadi_stk, fun = quantile, probs = 0.50, na.rm = TRUE)

  writeCDF(smadi_weekly,
    filename = paste0(path2smadi, "S-GRAFS/weekly/ubestarfm/", sitename, "/",
      format(DOI[k], "SMADI_ubESTARFM_weekly_100m_%Y%m%d.nc")),
    varname = "SMADI",
    zname = "time",
    compression = 9, missval = NA, overwrite = TRUE)

  # Reversed soil moisture condition index from S-GRAFS.
  rsmci_fl <- list.files(paste0(path2ci_site, "rsmci_grafs/daily"), full.names = TRUE, pattern = paste(week_dates, collapse = "|"))
  if (length(rsmci_fl) > 0) {
    rsmci_stk    <- rast(rsmci_fl)
    rsmci_weekly <- app(rsmci_stk, fun = quantile, probs = 0.50, na.rm = TRUE)
  } else {
    rsmci_weekly   <- rast(roi_100m)
    rsmci_weekly[] <- NA
  }

  writeCDF(rsmci_weekly, filename = paste0(path2ci_site, format(DOI[k], "rsmci_grafs/weekly/rSMCI_S-GRAFS_100m_%Y%m%d.nc")),
    varname = "rSMCI",
    zname = "time",
    compression = 9, missval = NA, overwrite = TRUE)

  # Reversed temperature condition index. Cloud affects LST most, so only days with more than 66% valid
  # pixels count, and a week needs at least two such days.
  rtci_fl  <- list.files(paste0(path2ci_site, "rtci/daily"), full.names = TRUE, pattern = paste(week_dates, collapse = "|"))
  rtci_stk <- rast(rtci_fl)

  valid_layers <- apply(as.array(rtci_stk), 3, function(x) sum(!is.na(x)) > 0.66 * ncell(x))

  if (sum(valid_layers) >= 2) {
    rtci_stk    <- rtci_stk[[valid_layers]]
    rtci_weekly <- app(rtci_stk, fun = quantile, probs = 0.50, na.rm = TRUE)
  } else {
    rtci_weekly   <- rast(roi_100m)
    rtci_weekly[] <- NA
  }

  writeCDF(rtci_weekly, filename = paste0(path2ci_site, format(DOI[k], "rtci/weekly/rTCI_ubESTARFM_100m_%Y%m%d.nc")),
    varname = "rTCI",
    zname = "time",
    compression = 9, missval = NA, overwrite = TRUE)

  # Vegetation condition index of the same week, without the lag of 14 days.
  vci_ub_fl <- list.files(paste0(path2ci_site, "vci_ub/daily"), full.names = TRUE, pattern = paste(week_dates, collapse = "|"))
  if (length(vci_ub_fl) > 0) {
    vci_ub_stk    <- rast(vci_ub_fl)
    vci_ub_weekly <- app(vci_ub_stk, fun = quantile, probs = 0.50, na.rm = TRUE)
  } else {
    vci_ub_weekly   <- rast(roi_100m)
    vci_ub_weekly[] <- NA
  }

  writeCDF(vci_ub_weekly, filename = paste0(path2ci_site, format(DOI[k], "vci_ub/weekly/VCI_ubESTARFM_100m_%Y%m%d.nc")),
    varname = "VCI",
    zname = "time",
    compression = 9, missval = NA, overwrite = TRUE)
}
