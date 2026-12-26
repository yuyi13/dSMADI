#!/usr/bin/env Rscript
# Script: step4.2_calculate_condition_indices_australia.R
# Objective: Calculate the daily soil moisture, temperature and vegetation condition indices for Australia on the grids of their inputs.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2025-08-17
# Inputs: Daily SMAP L2 soil moisture, Himawari LST at 10:00 local solar time and MODIS NDVI; monthly bounds of step 4.1.
# Outputs: <store>/1_multi_ci_aus/{smci,rsmci,tci,rtci,vci}/daily/
# Usage: Rscript pipeline/australia/step4.2_calculate_condition_indices_australia.R
# Dependencies: R packages terra, stringr, foreach, doParallel

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

library(terra)
library(stringr)
library(foreach)
library(doParallel)

# One worker per day.
cl <- makeCluster(20)
registerDoParallel(cl)

path2h8_lst    <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_himawari_lst_10am_local/"
path2brdf_ndvi <- "/datasets/work/d61-af-soilmoisture/work/MODIS_data/MCD43A4_BRDF/NDVI/"
path2smap      <- "/datasets/work/d61-af-soilmoisture/work/SatelliteSM/SMAP/global_daily_0.1deg_v2/"
path2cond      <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/aus/"

out_path_ci    <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/"

if (!dir.exists(paste0(out_path_ci, "smci/daily"))) {
  dir.create(paste0(out_path_ci, "smci/daily"), recursive = TRUE)
}
if (!dir.exists(paste0(out_path_ci, "rsmci/daily"))) {
  dir.create(paste0(out_path_ci, "rsmci/daily"), recursive = TRUE)
}
if (!dir.exists(paste0(out_path_ci, "tci/daily"))) {
  dir.create(paste0(out_path_ci, "tci/daily"), recursive = TRUE)
}
if (!dir.exists(paste0(out_path_ci, "rtci/daily"))) {
  dir.create(paste0(out_path_ci, "rtci/daily"), recursive = TRUE)
}
if (!dir.exists(paste0(out_path_ci, "vci/daily"))) {
  dir.create(paste0(out_path_ci, "vci/daily"), recursive = TRUE)
}

# The period ends 14 days after 2023 because the index uses the VCI of 14 days later.
DOI <- seq(as.Date("2016-01-01"), as.Date("2024-01-14"), by = "day")

foreach (k = seq_along(DOI), .packages = c("terra")) %dopar% {
  print(paste0("Processing date: ", DOI[k]))
  month_str <- format(DOI[k], "%m")

  # Bounds of the calendar month: 2.5th and 97.5th percentiles of 2016-2023 from step 4.1.
  smap_max <- rast(paste0(path2cond, "smap/smap_2016-2023_", month_str, "_max_0.975.tif"))
  smap_max <- crop(smap_max, ext(112, 154, -45, -10))
  smap_min <- rast(paste0(path2cond, "smap/smap_2016-2023_", month_str, "_min_0.025.tif"))
  smap_min <- crop(smap_min, ext(112, 154, -45, -10))
  lst_max  <- rast(paste0(path2cond, "lst/lst_2016-2023_", month_str, "_10am_local_max_0.975.tif"))
  lst_min  <- rast(paste0(path2cond, "lst/lst_2016-2023_", month_str, "_10am_local_min_0.025.tif"))
  ndvi_max <- rast(paste0(path2cond, "ndvi/ndvi_2016-2023_", month_str, "_max_0.975.tif"))
  ndvi_min <- rast(paste0(path2cond, "ndvi/ndvi_2016-2023_", month_str, "_min_0.025.tif"))

  # SMAP soil moisture; an empty map keeps the series complete when a file is missing.
  smap_file <- paste0(path2smap, format(DOI[k], "SMAP_L2SMP_10km_daily_%Y%m%d.nc"))
  if (file.exists(smap_file)) {
    smap <- rast(smap_file)
    smap <- crop(smap, ext(112, 154, -45, -10))
  } else {
    smap <- rast(ext(112, 154, -45, -10), res = 0.1, crs = "EPSG:4326")
    smap[] <- NA
  }

  # Soil moisture condition index: 0 at the dry bound and 1 at the wet bound. All indices are limited
  # to 0.025-0.975.
  smci <- (smap - smap_min) / (smap_max - smap_min)
  smci[smci < 0.025] <- 0.025
  smci[smci > 0.975] <- 0.975
  smci <- crop(smci, ext(112, 154, -45, -10))
  writeRaster(smci, paste0(out_path_ci, "smci/daily/", format(DOI[k], "%Y%m%d"), "_SMCI_SMAP_daily_10km.tif"), overwrite = TRUE)
  file.remove(paste0(out_path_ci, "smci/daily/", format(DOI[k], "%Y%m%d"), "_SMCI_SMAP_daily_10km.tif.aux.json"))

  # Reversed index (rSMCI), which increases with dryness.
  rsmci <- (smap_max - smap) / (smap_max - smap_min)
  rsmci[rsmci < 0.025] <- 0.025
  rsmci[rsmci > 0.975] <- 0.975
  rsmci <- crop(rsmci, ext(112, 154, -45, -10))
  writeRaster(rsmci, paste0(out_path_ci, "rsmci/daily/", format(DOI[k], "%Y%m%d"), "_rSMCI_SMAP_daily_10km.tif"), overwrite = TRUE)

  # Himawari LST at 10:00 local solar time everywhere (step 2.1).
  lst_file <- paste0(path2h8_lst, format(DOI[k], "%Y%m%d_AHI_ANU_LSTv1.4.1_10am_local_mosaiced.tif"))
  if (file.exists(lst_file)) {
    lst <- rast(lst_file)
  } else {
    lst <- rast(ext(112, 154, -45, -10), res = 0.02, crs = "EPSG:4326")
    lst[] <- NA
  }

  # Temperature condition index (TCI): 0 at the hot bound and 1 at the cold bound.
  tci  <- (lst_max - lst) / (lst_max - lst_min)
  tci[tci < 0.025] <- 0.025
  tci[tci > 0.975] <- 0.975
  writeRaster(tci, paste0(out_path_ci, "tci/daily/", format(DOI[k], "%Y%m%d"), "_TCI_Himawari_daily_2km.tif"), overwrite = TRUE)

  # Reversed index (rTCI), which increases with temperature.
  rtci <- (lst - lst_min) / (lst_max - lst_min)
  rtci[rtci < 0.025] <- 0.025
  rtci[rtci > 0.975] <- 0.975
  writeRaster(rtci, paste0(out_path_ci, "rtci/daily/", format(DOI[k], "%Y%m%d"), "_rTCI_Himawari_daily_2km.tif"), overwrite = TRUE)

  # MODIS NDVI and the vegetation condition index (VCI): 0 at the sparse bound and 1 at the green
  # bound.
  ndvi_file <- paste0(path2brdf_ndvi, format(DOI[k], "%Y%m%d_MCD43A4_NDVI_AusSubset.tif"))
  if (file.exists(ndvi_file)) {
    ndvi <- rast(ndvi_file)
  } else {
    ndvi <- rast(ext(112, 154, -45, -10), res = 0.005, crs = "EPSG:4326")
    ndvi[] <- NA
  }

  vci  <- (ndvi - ndvi_min) / (ndvi_max - ndvi_min)
  vci[vci < 0.025] <- 0.025
  vci[vci > 0.975] <- 0.975
  writeRaster(vci, paste0(out_path_ci, "vci/daily/", format(DOI[k], "%Y%m%d"), "_VCI_MODIS_daily_500m.tif"), overwrite = TRUE)
}
