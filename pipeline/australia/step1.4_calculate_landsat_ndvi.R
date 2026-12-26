#!/usr/bin/env Rscript
# Script: step1.4_calculate_landsat_ndvi.R
# Objective: Calculate the NDVI of every Landsat 8 and 9 scene of one tile from NBAR reflectance and mask cloud and cloud shadow.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2024-07-31
# Inputs: Red (band 4) and near-infrared (band 5) NBAR reflectance and fmask layers of the Geoscience Australia Landsat Collection 3; study_sites.csv.
# Outputs: <store>/0_landsat_ndvi/<site>/ (whole scenes) and <store>/0_ndvi_masked/<site>/ (masked, on the tile grid).
# Usage: Rscript pipeline/australia/step1.4_calculate_landsat_ndvi.R <site number 1-12>
# Dependencies: R packages terra, stringr

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

library(terra)
library(stringr)

# The site table gives the name, extent and Landsat path and row of the 12 tiles.
site_df    <- read.csv("/g/data/os22/users/yu/agri_drought/0_code/0_study_sites.csv")
extr_path  <- "/g/data/os22/users/yu/agri_drought/0_landsat_ndvi/"
ndvi_path  <- "/g/data/os22/users/yu/agri_drought/0_ndvi_masked/"
ga_path_l8 <- "/g/data/xu18/ga/ga_ls8c_ard_3/"
ga_path_l9 <- "/g/data/xu18/ga/ga_ls9c_ard_3/"

# The command line gives the site number, so that the 12 tiles can run as separate jobs.
args <- commandArgs(trailingOnly = TRUE)
k    <- as.numeric(args[1])

# Every grid in this workflow uses geographic coordinates on the WGS84 datum.
PROJ_LATLON <- "+proj=longlat +datum=WGS84"

# Target grid of the tile: 1 by 1 degree at 0.001 degree, about 100 m.
tile_number <- site_df$landsat_tile.s.[k]
roi         <- rast(ext(site_df$xmn[k], site_df$xmx[k], site_df$ymn[k], site_df$ymx[k]), res = 0.001, crs = PROJ_LATLON)

# The analysis-ready Landsat data are stored by path, row and date. The later steps read the masked
# NDVI from a folder that was renamed to 1_landsat_ndvi_masked.
l8_path  <- paste0(ga_path_l8, str_replace_all(site_df$landsat_tile.s.[k], "[_]", "/"))
l9_path  <- paste0(ga_path_l9, str_replace_all(site_df$landsat_tile.s.[k], "[_]", "/"))
out_path <- paste0(extr_path, site_df$sitename[k], "/")
out_ndvi <- paste0(ndvi_path, site_df$sitename[k], "/")

if (!dir.exists(out_path)) {
  dir.create(out_path, recursive = TRUE)
}
if (!dir.exists(out_ndvi)) {
  dir.create(out_ndvi, recursive = TRUE)
}

# Landsat 8: go through the folders of the years, months and days.
l8_dirs_yyyy <- list.files(l8_path, full.names = TRUE)

for (y in seq_along(l8_dirs_yyyy)) {
  l8_dirs_mm <- list.files(l8_dirs_yyyy[y], full.names = TRUE)

  for (m in seq_along(l8_dirs_mm)) {
    # Interim products, which are replaced later by the final ones, are left out.
    l8_dirs_dd <- list.files(l8_dirs_mm[m], full.names = TRUE)
    l8_dirs_dd <- l8_dirs_dd[!grepl("interim", l8_dirs_dd)]

    for (d in seq_along(l8_dirs_dd)) {
      b4 <- rast(list.files(l8_dirs_dd[d], pattern = "_band04.tif", full.names = TRUE)[1])
      b5 <- rast(list.files(l8_dirs_dd[d], pattern = "_band05.tif", full.names = TRUE)[1])

      # NDVI from the red (band 4) and near-infrared (band 5) reflectance.
      ndvi <- (b5 - b4) / (b5 + b4)

      # Classes 2 and 3 of the mask are cloud and cloud shadow.
      mask_file <- list.files(l8_dirs_dd[d], pattern = "_final_fmask.tif", full.names = TRUE)
      mask_rst  <- rast(mask_file)

      masked_ndvi <- mask(ndvi, mask_rst, maskvalues = c(2, 3))
      masked_ndvi <- project(masked_ndvi, roi, method = "near")

      lsat_date <- str_replace_all(str_sub(mask_file, -26, -17), "-", "")

      writeRaster(ndvi, paste0(out_path, "Landsat-8_NDVI_NBAR_", lsat_date, ".tif"), overwrite = TRUE)
      writeRaster(masked_ndvi, paste0(out_ndvi, "Landsat-8_NDVI_NBAR_cloudrm_", lsat_date, ".tif"), overwrite = TRUE)
    }
  }
}

# Landsat 9: go through the folders of the years, months and days.
l9_dirs_yyyy <- list.files(l9_path, full.names = TRUE)

for (y in seq_along(l9_dirs_yyyy)) {
  l9_dirs_mm <- list.files(l9_dirs_yyyy[y], full.names = TRUE)

  for (m in seq_along(l9_dirs_mm)) {
    l9_dirs_dd <- list.files(l9_dirs_mm[m], full.names = TRUE)
    l9_dirs_dd <- l9_dirs_dd[!grepl("interim", l9_dirs_dd)]

    for (d in seq_along(l9_dirs_dd)) {
      b4 <- rast(list.files(l9_dirs_dd[d], pattern = "_band04.tif", full.names = TRUE)[1])
      b5 <- rast(list.files(l9_dirs_dd[d], pattern = "_band05.tif", full.names = TRUE)[1])

      ndvi <- (b5 - b4) / (b5 + b4)

      mask_file <- list.files(l9_dirs_dd[d], pattern = "_final_fmask.tif", full.names = TRUE)
      mask_rst  <- rast(mask_file)

      masked_ndvi <- mask(ndvi, mask_rst, maskvalues = c(2, 3))
      masked_ndvi <- project(masked_ndvi, roi, method = "near")

      lsat_date <- str_replace_all(str_sub(mask_file, -26, -17), "-", "")

      writeRaster(ndvi, paste0(out_path, "Landsat-9_NDVI_NBAR_", lsat_date, ".tif"), overwrite = TRUE)
      writeRaster(masked_ndvi, paste0(out_ndvi, "Landsat-9_NDVI_NBAR_cloudrm_", lsat_date, ".tif"), overwrite = TRUE)
    }
  }
}
