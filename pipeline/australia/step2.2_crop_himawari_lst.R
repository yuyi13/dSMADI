#!/usr/bin/env Rscript
# Script: step2.2_crop_himawari_lst.R
# Objective: Crop the daily Himawari LST at the Landsat overpass time to the 12 tiles on the 0.001 degree grid.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: Unknown
# Inputs: Cloud-masked 10-minute Himawari LST (ANU, version 1.4.1); Landsat scenes with acquisition times (step 1.3); study_sites.csv.
# Outputs: <store>/2_himawari_lst_masked/<site>/AHI_ANU_LSTv1.4.1_cloudrm_<yyyymmddThhmm>.nc
# Usage: Rscript pipeline/australia/step2.2_crop_himawari_lst.R
# Dependencies: R packages terra, stringr, datetimeutils, ncdf4, foreach, doParallel

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

library(stringr)
library(terra)
library(foreach)
library(doParallel)
library(datetimeutils)

# The site table gives the name, extent and Landsat path and row of the 12 tiles.
site_df <- read.csv("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv")

# One worker per tile.
cl <- makeCluster(12)
registerDoParallel(cl)

# Dates of interest; the period starts before 2016 to give the fusion image pairs at its start.
DOI <- seq(as.Date("2015-08-01"), as.Date("2024-02-29"), by = "day")

path2h8_lst <- "/datasets/work/d61-af-soilmoisture/work/SatelliteLST/ANU_calib_bom_cma/"
path2time   <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/gadi_data/1_landsat_lst_masked_UTCtime/"
out_path    <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/2_himawari_lst_masked/"

foreach (i = seq_len(nrow(site_df)), .packages = c("terra", "datetimeutils", "stringr", "ncdf4")) %dopar% {
  # LST changes quickly in the morning, so the Himawari observation has to match the time of the
  # Landsat overpass, which ranges from about 00:00 UTC in the east to 02:00 UTC in the west.
  landsat_fl    <- list.files(paste0(path2time, site_df$sitename[i]), pattern = "LST_SW_cloudrm", full.names = TRUE)
  landsat_time  <- as.POSIXct(str_sub(landsat_fl, -19, -5), format = "%Y%m%dT%H%M%S", tz = "UTC")

  # Himawari observes every 10 minutes: take the observation closest to the first Landsat scene and
  # use the same time for all days.
  landsat_10min <- roundPOSIXt(landsat_time, "10 min")
  landsat_10min <- format(landsat_10min, "%H%M")[1]

  # Each file holds one hour, given by its start and end in the file name.
  landsat_hour    <- roundPOSIXt(landsat_time, "1 hour")
  hima_hour_start <- format(landsat_hour, "%H%M")[1]
  hima_hour_end   <- paste0(substr(hima_hour_start, 1, 2), "50")

  print(list(site_df$sitename[i], landsat_10min))

  # Every grid in this workflow uses geographic coordinates on the WGS84 datum.
  PROJ_LATLON <- "+proj=longlat +datum=WGS84"

  # Target grid of the tile: 1 by 1 degree at 0.001 degree, about 100 m.
  roi <- rast(ext(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i]), res = 0.001, crs = PROJ_LATLON)

  output <- paste0(out_path, site_df$sitename[i], "/")
  if (!dir.exists(output)) {
    dir.create(output, recursive = TRUE)
  }

  for (k in seq_along(DOI)) {
    lst_file <- paste0(path2h8_lst, format(DOI[k], "%Y/%m/%d/%Y%m%dT"), hima_hour_start, "-", hima_hour_end,
      "_AHI_ANU_LSTv1.4.1_AusSubset_CloudMasked.nc")

    if (file.exists(lst_file)) {
      lst_hourly <- rast(lst_file)
      layer_idx  <- which(format(time(lst_hourly), "%H%M") == landsat_10min)
      lst_chosen <- lst_hourly[[layer_idx]]

      # The nearest neighbour keeps the values of the 2 km pixels.
      lst_roi    <- project(lst_chosen, roi, method = "near")
      writeCDF(lst_roi, paste0(output, "AHI_ANU_LSTv1.4.1_cloudrm_", format(DOI[k], "%Y%m%d"), "T", landsat_10min, ".nc"),
        varname = "LST", overwrite = TRUE)
    } else {
      # An empty map keeps the series complete when the file of the day is missing.
      writeCDF(roi, paste0(output, "AHI_ANU_LSTv1.4.1_cloudrm_", format(DOI[k], "%Y%m%d"), "T", landsat_10min, ".nc"),
        varname = "LST", overwrite = TRUE)
    }
  }
}
