#!/usr/bin/env Rscript
# Script: step2.1_compose_himawari_lst_10am.R
# Objective: Compose daily Himawari LST maps of Australia at 10:00 local solar time from the 10-minute observations.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2026-01-12
# Inputs: Cloud-masked 10-minute Himawari LST of the Australian National University (ANU), version 1.4.1.
# Outputs: <store>/1_himawari_lst_10am_local/<yyyymmdd>_AHI_ANU_LSTv1.4.1_10am_local_AusMosaic.tif
# Usage: Rscript pipeline/australia/step2.1_compose_himawari_lst_10am.R
# Dependencies: R packages terra, raster, stringr, streamMetabolizer, lubridate

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

library(raster)
library(terra)
library(stringr)
library(streamMetabolizer)
library(lubridate)

# Every grid in this workflow uses geographic coordinates on the WGS84 datum.
PROJ_LATLON <- "+proj=longlat +datum=WGS84"

# The hourly input files hold six 10-minute layers each.
path2h8_lst    <- "/datasets/work/d61-af-soilmoisture/work/SatelliteLST/ANU_calib_bom_cma/"
out_path       <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_himawari_lst_10am_local/"

# Dates of interest. The times are UTC.
DOI <- seq(as.POSIXct("2016-01-01", tz = "UTC"), as.POSIXct("2023-12-31", tz = "UTC"), by = "day")

# At a given moment the local solar time differs across the continent by almost three hours. This
# loop finds, for every column of the 0.02 degree grid, the UTC time at which the local mean solar
# time is 10:00, in seconds after 00:00 UTC.
aus_time_mtx <- matrix(NA, nrow = 1750, ncol = 2100)

for (ll in seq_len(ncol(aus_time_mtx))) {
  aus_lon      <- 112.01 + 0.02 * (ll - 1)

  # The function reads the first argument as solar time, whatever time zone the object carries.
  aus_utc_time <- convert_solartime_to_UTC(as.POSIXct("2016-01-01 10:00:00", tz = "UTC"),
    longitude = aus_lon, time.type = "mean solar")
  print(aus_utc_time)

  aus_utc_seconds  <- seconds(aus_utc_time)
  aus_utc_baseline <- seconds(as.POSIXct("2016-01-01 00:00:00", tz = "UTC"))

  aus_time_mtx[, ll] <- aus_utc_seconds - aus_utc_baseline
}

# The same values as a map, to check the pattern: 10:00 local solar time is 00:00 UTC at 150.41
# degrees east.
aus_utc_rst <- rast(aus_time_mtx, extent = ext(112, 154, -45, -10), crs = PROJ_LATLON)

# The continent is divided into strips of longitude that share one 10-minute observation, from
# 23:40 UTC of the day before (-1200 seconds) in the east to 02:30 UTC (9000 seconds) in the west.
aus_lon_row  <- seq(112.01, 154, by = 0.02)
aus_time_row <- aus_time_mtx[1, ]
time_seq     <- seq(-1200, 9600, by = 600)

for (k in seq_along(DOI)) {
  print(paste0("Processing ", DOI[k]))

  lst_list <- c()

  for (j in 1:(length(time_seq) - 1)) {
    # Start and end of this 10-minute interval.
    time_range <- c(time_seq[j], time_seq[j + 1])
    time_stamp <- DOI[k] + seconds(time_range)

    # File of the hour that holds the observation.
    lst_file   <- paste0(path2h8_lst, format(time_stamp[1], "%Y/%m/%d/%Y%m%dT%H00-%H50_AHI_ANU_LSTv1.4.1_AusSubset_CloudMasked.nc"))

    if (file.exists(lst_file)) {
      # Layer of the observation at the start of the interval.
      lst_stk    <- rast(lst_file)
      lst_select <- lst_stk[[which(time(lst_stk) == time_stamp[1])]]

      # Columns whose 10:00 falls in the interval.
      lon_idx    <- which(aus_time_row >= time_range[1] & aus_time_row < time_range[2])
      lon_range  <- c(aus_lon_row[lon_idx][1] - 0.01, aus_lon_row[lon_idx][length(lon_idx)] + 0.01)

      lst_subset <- crop(lst_select, extent(lon_range[1], lon_range[2], -45, -10))
      lst_list   <- c(lst_list, lst_subset)
    }
  }

  # Join the strips to one map of the continent.
  lst_list$fun   <- "mean"
  lst_10am_local <- do.call(mosaic, lst_list)

  writeRaster(lst_10am_local, paste0(out_path, format(DOI[k], "%Y%m%d"), "_AHI_ANU_LSTv1.4.1_10am_local_AusMosaic.tif"), overwrite = TRUE)
  file.remove(paste0(out_path, format(DOI[k], "%Y%m%d"), "_AHI_ANU_LSTv1.4.1_10am_local_AusMosaic.tif.aux.json"))
}
