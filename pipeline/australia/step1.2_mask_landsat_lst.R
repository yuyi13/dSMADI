#!/usr/bin/env Rscript
# Script: step1.2_mask_landsat_lst.R
# Objective: Mask cloud and cloud shadow in the Landsat LST scenes and resample them to the 0.001 degree tile grids.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2024-07-31
# Inputs: Landsat LST scenes of step 1.1; fmask layers of the Geoscience Australia Landsat Collection 3 surface reflectance; study_sites.csv.
# Outputs: <store>/1_landsat_lst_masked/<site>/Landsat-{8,9}_LST_SW_cloudrm_<yyyymmdd>.tif
# Usage: Rscript pipeline/australia/step1.2_mask_landsat_lst.R
# Dependencies: R packages terra, stringr, foreach, doParallel

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

library(terra)
library(stringr)
library(foreach)
library(doParallel)

# The site table gives the name, extent and Landsat path and row of the 12 tiles.
site_df <- read.csv("/g/data/os22/users/yu/agri_drought/0_code/0_study_sites.csv")

# One worker per tile.
cl <- makeCluster(12)
registerDoParallel(cl)

foreach (k = 1:12, .combine = cbind, .packages = c("stringr", "terra")) %dopar% {
  # Every grid in this workflow uses geographic coordinates on the WGS84 datum.
  PROJ_LATLON <- "+proj=longlat +datum=WGS84"

  print(site_df$sitename[k])

  # Target grid of the tile: 1 by 1 degree at 0.001 degree, about 100 m.
  roi <- rast(ext(site_df$xmn[k], site_df$xmx[k], site_df$ymn[k], site_df$ymx[k]), res = 0.001, crs = PROJ_LATLON)

  path2lst   <- paste0("/g/data/os22/users/yu/agri_drought/0_landsat_lst/", site_df$landsat_tile.s.[k], "/")

  # The cloud mask comes from the analysis-ready Landsat data of Geoscience Australia, stored by
  # path, row and date.
  path2ga_l8 <- paste("/g/data/xu18/ga/ga_ls8c_ard_3", str_replace(site_df$landsat_tile.s.[k], "_", "/"), sep = "/")
  path2ga_l9 <- paste("/g/data/xu18/ga/ga_ls9c_ard_3", str_replace(site_df$landsat_tile.s.[k], "_", "/"), sep = "/")

  out_lst    <- paste0("/g/data/os22/users/yu/agri_drought/1_landsat_lst_masked/", site_df$sitename[k], "/")

  if (!dir.exists(out_lst)) {
    dir.create(out_lst, recursive = TRUE)
  }

  # Keep the terrain-corrected (L1TP) scenes of Landsat 8 and 9; the file name holds the date.
  fl   <- list.files(path2lst, pattern = "LC08_L1TP|LC09_L1TP")
  yyyy <- substr(fl, 18, 21)
  mm   <- substr(fl, 22, 23)
  dd   <- substr(fl, 24, 25)

  for (i in seq_along(fl)) {
    print(fl[i])

    # Find the mask of the same satellite and date.
    if (substr(fl[i], 1, 4) == "LC08") {
      path2mask      <- paste(path2ga_l8, yyyy[i], mm[i], dd[i], sep = "/")
      outname_prefix <- "Landsat-8_LST_SW_cloudrm_"
    } else {
      path2mask      <- paste(path2ga_l9, yyyy[i], mm[i], dd[i], sep = "/")
      outname_prefix <- "Landsat-9_LST_SW_cloudrm_"
    }

    mask_rst <- rast(list.files(path2mask, pattern = "_final_fmask.tif", full.names = TRUE))
    lst_rst  <- rast(paste0(path2lst, fl[i]))

    # Resample both to the tile grid with the nearest neighbour, which keeps the mask classes.
    mask_rst <- project(mask_rst, roi, method = "near")
    lst_rst  <- project(lst_rst, roi, method = "near")

    # Classes of the mask: 0 no data, 1 clear, 2 cloud, 3 cloud shadow, 4 snow, 5 water. Cloud and
    # cloud shadow are removed.
    masked_lst <- mask(lst_rst, mask_rst, maskvalues = c(2, 3))

    writeRaster(masked_lst, paste0(out_lst, outname_prefix, yyyy[i], mm[i], dd[i], ".tif"), overwrite = TRUE)
  }
}
