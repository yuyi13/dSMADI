#!/usr/bin/env Rscript
# Script: step4.1_calculate_bounds_australia.R
# Objective: Calculate the monthly lower and upper bounds (2.5th and 97.5th percentiles, 2016-2023) of soil moisture, LST and NDVI for Australia.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2025-07-03
# Inputs: Daily SMAP L2 and S-GRAFS soil moisture, Himawari LST at 10:00 local solar time (step 2.1) and MODIS NDVI.
# Outputs: <store>/1_cond_index_cap/ci/aus/{smap,grafs,lst,ndvi}/, two maps per calendar month.
# Usage: Rscript pipeline/australia/step4.1_calculate_bounds_australia.R
# Dependencies: R packages terra, stringr, foreach, doParallel

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

library(terra)
library(stringr)
library(foreach)
library(doParallel)

# Three months at a time, because each month loads eight years of daily maps.
cl <- makeCluster(3)
registerDoParallel(cl)

path2h8_lst    <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_himawari_lst_10am_local/"
path2brdf_ndvi <- "/datasets/work/d61-af-soilmoisture/work/MODIS_data/MCD43A4_BRDF/NDVI/"
path2smap      <- "/datasets/work/d61-af-soilmoisture/work/SatelliteSM/SMAP/global_daily_0.1deg_v2/"
path2grafs     <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/S-GRAFS/SM_vol_1km/"

out_path       <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/aus/"

# The bounds are calculated per pixel and calendar month, which removes the seasonal cycle from the
# condition indices.
foreach (m = 1:12, .packages = c("terra", "stringr")) %dopar% {
  DOI <- seq(as.Date("2016-01-01"), as.Date("2023-12-31"), by = "day")

  smap_fl  <- list.files(path2smap, full.names = TRUE, pattern = ".nc$")
  grafs_fl <- list.files(path2grafs, full.names = TRUE, pattern = ".nc$")
  lst_fl   <- list.files(path2h8_lst, pattern = ".tif$", full.names = TRUE)
  ndvi_fl  <- list.files(path2brdf_ndvi, full.names = TRUE, pattern = ".tif$")

  # Days of this calendar month in all eight years.
  month_idx  <- which(format(DOI, "%m") == str_pad(m, 2, pad = "0", side = "left"))
  chosen_DOI <- DOI[month_idx]

  # Files of these days; the file names hold the dates.
  smap_select_idx <- as.Date(str_sub(smap_fl, -11, -4), "%Y%m%d") %in% chosen_DOI
  chosen_smap_fl  <- smap_fl[smap_select_idx]

  grafs_select_idx <- as.Date(str_sub(grafs_fl, -11, -4), "%Y%m%d") %in% chosen_DOI
  chosen_grafs_fl  <- grafs_fl[grafs_select_idx]

  lst_select_idx <- as.Date(str_sub(lst_fl, -50, -43), "%Y%m%d") %in% chosen_DOI
  chosen_lst_fl  <- lst_fl[lst_select_idx]

  ndvi_select_idx <- as.Date(str_sub(ndvi_fl, -35, -28), "%Y%m%d") %in% chosen_DOI
  chosen_ndvi_fl  <- ndvi_fl[ndvi_select_idx]

  print(paste0("processing smap max and min for month: ", str_pad(m, 2, pad = "0", side = "left")))
  # SMAP L2 soil moisture on the 0.1 degree grid.
  smap_stk   <- rast(chosen_smap_fl)
  smap_quant <- quantile(smap_stk, probs = c(0.025, 0.975), na.rm = TRUE)

  smap_min <- smap_quant[[1]]
  smap_max <- smap_quant[[2]]

  writeRaster(smap_min, paste0(out_path, "smap/smap_2016-2023_", str_pad(m, 2, pad = "0", side = "left"), "_min_0.025.tif"), overwrite = TRUE)
  writeRaster(smap_max, paste0(out_path, "smap/smap_2016-2023_", str_pad(m, 2, pad = "0", side = "left"), "_max_0.975.tif"), overwrite = TRUE)

  rm(smap_stk)

  print(paste0("processing grafs max and min for month: ", str_pad(m, 2, pad = "0", side = "left")))
  # S-GRAFS soil moisture at 1 km. Each file holds the volumetric soil moisture and the wetness; the
  # odd layers are the volumetric soil moisture.
  grafs_stk   <- rast(chosen_grafs_fl)
  grafs_stk   <- grafs_stk[[seq(1, nlyr(grafs_stk), by = 2)]]
  grafs_quant <- quantile(grafs_stk, probs = c(0.025, 0.975), na.rm = TRUE)

  grafs_min <- grafs_quant[[1]]
  grafs_max <- grafs_quant[[2]]

  writeRaster(grafs_min, paste0(out_path, "grafs/grafs_2016-2023_", str_pad(m, 2, pad = "0", side = "left"), "_min_0.025.tif"), overwrite = TRUE)
  writeRaster(grafs_max, paste0(out_path, "grafs/grafs_2016-2023_", str_pad(m, 2, pad = "0", side = "left"), "_max_0.975.tif"), overwrite = TRUE)

  rm(grafs_stk)

  print(paste0("processing lst max and min for month: ", str_pad(m, 2, pad = "0", side = "left")))
  # Himawari LST at 10:00 local solar time on the 0.02 degree grid.
  lst_stk   <- rast(chosen_lst_fl)
  lst_quant <- quantile(lst_stk, probs = c(0.025, 0.975), na.rm = TRUE)

  lst_min <- lst_quant[[1]]
  lst_max <- lst_quant[[2]]

  writeRaster(lst_min, paste0(out_path, "lst/lst_2016-2023_", str_pad(m, 2, pad = "0", side = "left"), "_10am_local_min_0.025.tif"), overwrite = TRUE)
  writeRaster(lst_max, paste0(out_path, "lst/lst_2016-2023_", str_pad(m, 2, pad = "0", side = "left"), "_10am_local_max_0.975.tif"), overwrite = TRUE)

  rm(lst_stk)

  print(paste0("processing ndvi max and min for month: ", str_pad(m, 2, pad = "0", side = "left")))
  # MODIS NDVI on the 0.005 degree grid.
  ndvi_stk   <- rast(chosen_ndvi_fl)
  ndvi_quant <- quantile(ndvi_stk, probs = c(0.025, 0.975), na.rm = TRUE)

  ndvi_min <- ndvi_quant[[1]]
  ndvi_max <- ndvi_quant[[2]]

  writeRaster(ndvi_min, paste0(out_path, "ndvi/ndvi_2016-2023_", str_pad(m, 2, pad = "0", side = "left"), "_min_0.025.tif"), overwrite = TRUE)
  writeRaster(ndvi_max, paste0(out_path, "ndvi/ndvi_2016-2023_", str_pad(m, 2, pad = "0", side = "left"), "_max_0.975.tif"), overwrite = TRUE)

  rm(ndvi_stk)
}
