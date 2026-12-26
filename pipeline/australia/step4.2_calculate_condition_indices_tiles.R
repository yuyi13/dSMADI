#!/usr/bin/env Rscript
# Script: step4.2_calculate_condition_indices_tiles.R
# Objective: Calculate the daily soil moisture, temperature and vegetation condition indices for the 12 tiles at 100 m.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2025-07-23
# Inputs: Daily SMAP L2 and S-GRAFS soil moisture; fused LST and NDVI of stage 3; monthly bounds of step 4.1.
# Outputs: <store>/4_multi_ci_local/<site>/{rsmci,rsmci_grafs,tci,rtci,vci,vci_ub}/daily/
# Usage: Rscript pipeline/australia/step4.2_calculate_condition_indices_tiles.R
# Dependencies: R packages terra, stringr, ncdf4, foreach, doParallel

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

library(terra)
library(stringr)
library(foreach)
library(doParallel)

# One worker per tile.
cl <- makeCluster(12)
registerDoParallel(cl)

# The site table gives the name, extent and Landsat path and row of the 12 tiles.
site_df <- read.csv("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv")

path2cond         <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/local/"
path2cond_smap    <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/aus/smap/"
path2cond_grafs   <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/aus/grafs/"
path2lst_100m     <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_lst/"
path2ndvi_100m    <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_ndvi/"
path2ndvi_100m_ub <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_ndvi_ubestarfm/"
path2smap         <- "/datasets/work/d61-af-soilmoisture/work/SatelliteSM/SMAP/global_daily_0.1deg_v2/"
path2grafs        <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/S-GRAFS/SM_vol_1km/"

out_path          <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/4_multi_ci_local/"

foreach (i = seq_len(nrow(site_df)), .packages = c("terra", "ncdf4")) %dopar% {
  site_df  <- read.csv("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv")
  sitename <- site_df$sitename[i]
  print(paste0("Processing site: ", sitename))

  # The period ends 14 days after 2023 because the index uses the VCI of 14 days later.
  DOI <- seq(as.Date("2016-01-01"), as.Date("2024-01-14"), by = "day")

  # Target grid of the tile: 1 by 1 degree at 0.001 degree, about 100 m.
  roi_100m   <- rast(ext(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i]), res = 0.001, crs = "+proj=longlat +datum=WGS84")
  roi_100m[] <- NA

  output   <- paste0(out_path, sitename, "/")
  if (!dir.exists(paste0(output, "rsmci/daily"))) {
    dir.create(paste0(output, "rsmci/daily"), recursive = TRUE)
  }
  if (!dir.exists(paste0(output, "rsmci_grafs/daily"))) {
    dir.create(paste0(output, "rsmci_grafs/daily"), recursive = TRUE)
  }
  if (!dir.exists(paste0(output, "tci/daily"))) {
    dir.create(paste0(output, "tci/daily"), recursive = TRUE)
  }
  if (!dir.exists(paste0(output, "rtci/daily"))) {
    dir.create(paste0(output, "rtci/daily"), recursive = TRUE)
  }
  if (!dir.exists(paste0(output, "vci/daily"))) {
    dir.create(paste0(output, "vci/daily"), recursive = TRUE)
  }
  if (!dir.exists(paste0(output, "vci_ub/daily"))) {
    dir.create(paste0(output, "vci_ub/daily"), recursive = TRUE)
  }

  for (k in seq_along(DOI)) {
    month_str <- format(DOI[k], "%m")

    # Bounds of the calendar month from step 4.1. The bounds of the coarse soil moisture are resampled
    # to the tile grid with bilinear interpolation, like the soil moisture itself.
    smap_max      <- rast(paste0(path2cond_smap, "smap_2016-2023_", month_str, "_max_0.975.tif"))
    smap_max_roi  <- project(smap_max, roi_100m, method = "bilinear")
    smap_min      <- rast(paste0(path2cond_smap, "smap_2016-2023_", month_str, "_min_0.025.tif"))
    smap_min_roi  <- project(smap_min, roi_100m, method = "bilinear")
    grafs_max     <- rast(paste0(path2cond_grafs, "grafs_2016-2023_", month_str, "_max_0.975.tif"))
    grafs_max_roi <- project(grafs_max, roi_100m, method = "bilinear")
    grafs_min     <- rast(paste0(path2cond_grafs, "grafs_2016-2023_", month_str, "_min_0.025.tif"))
    grafs_min_roi <- project(grafs_min, roi_100m, method = "bilinear")

    lst_max     <- rast(paste0(path2cond, sitename, "/lst/lst_2016-2023_", month_str, "_max_0.975.tif"))
    lst_min     <- rast(paste0(path2cond, sitename, "/lst/lst_2016-2023_", month_str, "_min_0.025.tif"))
    ndvi_max    <- rast(paste0(path2cond, sitename, "/ndvi/ndvi_2016-2023_", month_str, "_max_0.975.tif"))
    ndvi_min    <- rast(paste0(path2cond, sitename, "/ndvi/ndvi_2016-2023_", month_str, "_min_0.025.tif"))
    ndvi_ub_max <- rast(paste0(path2cond, sitename, "/ndvi_ub/ndvi_ub_2016-2023_", month_str, "_max_0.975.tif"))
    ndvi_ub_min <- rast(paste0(path2cond, sitename, "/ndvi_ub/ndvi_ub_2016-2023_", month_str, "_min_0.025.tif"))

    smap_file    <- paste0(path2smap, format(DOI[k], "SMAP_L2SMP_10km_daily_%Y%m%d.nc"))
    grafs_file   <- paste0(path2grafs, format(DOI[k], "soil_moisture_vol_1km_%Y%m%d.nc"))
    lst_file     <- list.files(paste0(path2lst_100m, sitename), pattern = paste0("ubESTARFM_LST_100m_", format(DOI[k], "%Y%m%d")), full.names = TRUE)
    ndvi_file    <- paste0(path2ndvi_100m, sitename, format(DOI[k], "/ESTARFM_NDVI_NBAR_100m_%Y%m%d.tif"))
    ndvi_ub_file <- paste0(path2ndvi_100m_ub, sitename, format(DOI[k], "/ubESTARFM_NDVI_NBAR_100m_%Y%m%d.tif"))

    # A day is processed only when the inputs are complete.
    if (file.exists(smap_file) & file.exists(grafs_file) & file.exists(lst_file) & file.exists(ndvi_file)) {
      # Reversed soil moisture condition index (rSMCI) from SMAP, which increases with dryness. All
      # indices are limited to 0.025-0.975.
      smap     <- rast(smap_file)
      smap_roi <- project(smap, roi_100m, method = "bilinear")

      rsmci    <- (smap_max_roi - smap_roi) / (smap_max_roi - smap_min_roi)
      rsmci[rsmci > 0.975] <- 0.975
      rsmci[rsmci < 0.025] <- 0.025
      writeRaster(rsmci, paste0(output, "rsmci/daily/rSMCI_SMAP_10km_", format(DOI[k], "%Y%m%d"), ".tif"), overwrite = TRUE)

      # rSMCI from the 1 km S-GRAFS soil moisture, which enters the published index. The first layer is
      # the volumetric soil moisture.
      grafs     <- rast(grafs_file)[[1]]
      grafs_roi <- project(grafs, roi_100m, method = "bilinear")

      rsmci_grafs <- (grafs_max_roi - grafs_roi) / (grafs_max_roi - grafs_min_roi)
      rsmci_grafs[rsmci_grafs > 0.975] <- 0.975
      rsmci_grafs[rsmci_grafs < 0.025] <- 0.025
      writeRaster(rsmci_grafs, paste0(output, "rsmci_grafs/daily/rSMCI_S-GRAFS_1km_", format(DOI[k], "%Y%m%d"), ".tif"), overwrite = TRUE)

      # Temperature condition index (TCI) and its reversed form (rTCI), which increases with temperature.
      lst      <- rast(lst_file)

      tci      <- (lst_max - lst) / (lst_max - lst_min)
      tci[tci > 0.975] <- 0.975
      tci[tci < 0.025] <- 0.025
      writeRaster(tci, paste0(output, "tci/daily/TCI_ubESTARFM_100m_", format(DOI[k], "%Y%m%d"), ".tif"), overwrite = TRUE)

      rtci     <- (lst - lst_min) / (lst_max - lst_min)
      rtci[rtci > 0.975] <- 0.975
      rtci[rtci < 0.025] <- 0.025
      writeRaster(rtci, paste0(output, "rtci/daily/rTCI_ubESTARFM_100m_", format(DOI[k], "%Y%m%d"), ".tif"), overwrite = TRUE)

      # Vegetation condition index (VCI) from the two NDVI versions. The one from ubESTARFM enters the
      # published index.
      ndvi     <- rast(ndvi_file)
      vci      <- (ndvi - ndvi_min) / (ndvi_max - ndvi_min)
      vci[vci > 0.975] <- 0.975
      vci[vci < 0.025] <- 0.025
      writeRaster(vci, paste0(output, "vci/daily/VCI_ESTARFM_100m_", format(DOI[k], "%Y%m%d"), ".tif"), overwrite = TRUE)

      ndvi_ub  <- rast(ndvi_ub_file)
      vci_ub   <- (ndvi_ub - ndvi_ub_min) / (ndvi_ub_max - ndvi_ub_min)
      vci_ub[vci_ub > 0.975] <- 0.975
      vci_ub[vci_ub < 0.025] <- 0.025
      writeRaster(vci_ub, paste0(output, "vci_ub/daily/VCI_ubESTARFM_100m_", format(DOI[k], "%Y%m%d"), ".tif"), overwrite = TRUE)
    }
  }
}
