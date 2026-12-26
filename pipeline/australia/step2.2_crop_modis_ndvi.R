#!/usr/bin/env Rscript
# Script: step2.2_crop_modis_ndvi.R
# Objective: Crop the daily MODIS NBAR NDVI to the 12 tiles on the 0.001 degree grid.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: Unknown
# Inputs: Daily NDVI from MODIS MCD43A4 NBAR reflectance; study_sites.csv.
# Outputs: <store>/2_modis_ndvi_nbar/<site>/MCD43A4_NDVI_NBAR_<yyyymmdd>.tif
# Usage: Rscript pipeline/australia/step2.2_crop_modis_ndvi.R
# Dependencies: R packages terra, stringr, ncdf4, foreach, doParallel

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

library(stringr)
library(terra)
library(foreach)
library(doParallel)

# The site table gives the name, extent and Landsat path and row of the 12 tiles.
site_df <- read.csv("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv")

# One worker per tile.
cl <- makeCluster(12)
registerDoParallel(cl)

# Dates of interest; the period starts before 2016 to give the fusion image pairs at its start.
DOI <- seq(as.Date("2015-08-01"), as.Date("2024-03-31"), by = "day")

path2ndvi_mdis <- "/datasets/work/d61-af-soilmoisture/work/MODIS_data/MCD43A4_BRDF/NDVI/"
path2ndvi_lsat <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/gadi_data/1_landsat_ndvi_masked/"
out_path       <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/2_modis_ndvi_nbar/"

foreach (i = seq_len(nrow(site_df)), .packages = c("terra", "stringr", "ncdf4")) %dopar% {
  # Every grid in this workflow uses geographic coordinates on the WGS84 datum.
  PROJ_LATLON <- "+proj=longlat +datum=WGS84"

  # Target grid of the tile: 1 by 1 degree at 0.001 degree, about 100 m.
  roi <- rast(ext(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i]), res = 0.001, crs = PROJ_LATLON)

  output <- paste0(out_path, site_df$sitename[i], "/")
  if (!dir.exists(output)) {
    dir.create(output, recursive = TRUE)
  }

  for (k in seq_along(DOI)) {
    ndvi_file <- paste0(path2ndvi_mdis, format(DOI[k], "%Y%m%d_MCD43A4_NDVI_AusSubset.tif"))

    if (file.exists(ndvi_file)) {
      # The nearest neighbour keeps the values of the 500 m pixels.
      ndvi_rst <- rast(ndvi_file)
      ndvi_roi <- project(ndvi_rst, roi, method = "near")
      writeRaster(ndvi_roi, paste0(output, "MCD43A4_NDVI_NBAR_", format(DOI[k], "%Y%m%d.tif")), overwrite = TRUE)
    } else {
      # An empty map keeps the series complete when the file of the day is missing.
      writeRaster(roi, paste0(output, "MCD43A4_NDVI_NBAR_", format(DOI[k], "%Y%m%d.tif")), overwrite = TRUE)
    }
  }
}
