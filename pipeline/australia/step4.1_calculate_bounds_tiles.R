#!/usr/bin/env Rscript
# Script: step4.1_calculate_bounds_tiles.R
# Objective: Calculate the monthly lower and upper bounds (2.5th and 97.5th percentiles, 2016-2023) of the fused 100 m LST and NDVI for the 12 tiles.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2024-09-27
# Inputs: Fused LST (step 3.1) and NDVI (steps 3.2 and 3.3); upscaled 100 m soil moisture of the Yanco tile.
# Outputs: <store>/1_cond_index_cap/ci/local/<site>/{lst,ndvi,ndvi_ub}/ and Yanco/sm_upscaled/, two maps per calendar month.
# Usage: Rscript pipeline/australia/step4.1_calculate_bounds_tiles.R
# Dependencies: R packages terra, stringr, foreach, doParallel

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

# The NDVI fused with ubESTARFM enters the published index; the NDVI fused with the original ESTARFM
# serves the comparison.
path2lst_100m     <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_lst/"
path2ndvi_100m    <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_ndvi/"
path2ndvi_100m_ub <- "/scratch3/yu071/agri_drought/3_ubestarfm_ndvi/"
path2upscale      <- "/datasets/work/d61-af-soilmoisture/work/model_averaging/4_upscaled_sm/100m/global/rf/"

out_path          <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/local/"

# The bounds are calculated per pixel and calendar month, which removes the seasonal cycle from the
# condition indices.
foreach (i = seq_len(nrow(site_df)), .packages = c("terra", "stringr")) %dopar% {
  site_df <- read.csv("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv")

  DOI <- seq(as.Date("2016-01-01"), as.Date("2023-12-31"), by = "day")

  sitename <- site_df$sitename[i]
  print(paste0("Processing site: ", sitename))

  lst_fl     <- list.files(paste0(path2lst_100m, sitename), full.names = TRUE, pattern = ".tif$")
  ndvi_fl    <- list.files(paste0(path2ndvi_100m, sitename), full.names = TRUE, pattern = ".tif$")
  ndvi_ub_fl <- list.files(paste0(path2ndvi_100m_ub, sitename), full.names = TRUE, pattern = ".tif$")

  for (m in 1:12) {
    # Days of this calendar month in all eight years.
    month_idx  <- which(format(DOI, "%m") == str_pad(m, 2, pad = "0", side = "left"))
    chosen_DOI <- DOI[month_idx]

    # Files of these days; the file names hold the dates.
    lst_select_idx  <- as.Date(str_sub(lst_fl, -17, -10), "%Y%m%d") %in% chosen_DOI
    chosen_lst_fl   <- lst_fl[lst_select_idx]

    ndvi_select_idx <- as.Date(str_sub(ndvi_fl, -12, -5), "%Y%m%d") %in% chosen_DOI
    chosen_ndvi_fl  <- ndvi_fl[ndvi_select_idx]

    ndvi_ub_select_idx <- as.Date(str_sub(ndvi_ub_fl, -12, -5), "%Y%m%d") %in% chosen_DOI
    chosen_ndvi_ub_fl  <- ndvi_ub_fl[ndvi_ub_select_idx]

    # One output folder per variable.
    lst_output <- paste0(out_path, sitename, "/lst/")
    if (!dir.exists(lst_output)) {
      dir.create(lst_output, recursive = TRUE)
    }
    ndvi_output <- paste0(out_path, sitename, "/ndvi/")
    if (!dir.exists(ndvi_output)) {
      dir.create(ndvi_output, recursive = TRUE)
    }
    ndvi_ub_output <- paste0(out_path, sitename, "/ndvi_ub/")
    if (!dir.exists(ndvi_ub_output)) {
      dir.create(ndvi_ub_output, recursive = TRUE)
    }

    # LST fused with ubESTARFM.
    lst_stk   <- rast(chosen_lst_fl)
    lst_quant <- quantile(lst_stk, probs = c(0.025, 0.975), na.rm = TRUE)

    lst_min   <- lst_quant[[1]]
    writeRaster(lst_min, paste0(lst_output, "lst_2016-2023_", str_pad(m, 2, pad = "0", side = "left"), "_min_0.025.tif"), overwrite = TRUE)
    lst_max   <- lst_quant[[2]]
    writeRaster(lst_max, paste0(lst_output, "lst_2016-2023_", str_pad(m, 2, pad = "0", side = "left"), "_max_0.975.tif"), overwrite = TRUE)

    rm(lst_stk)

    # NDVI fused with ESTARFM.
    ndvi_stk   <- rast(chosen_ndvi_fl)
    ndvi_quant <- quantile(ndvi_stk, probs = c(0.025, 0.975), na.rm = TRUE)

    ndvi_min  <- ndvi_quant[[1]]
    writeRaster(ndvi_min, paste0(ndvi_output, "ndvi_2016-2023_", str_pad(m, 2, pad = "0", side = "left"), "_min_0.025.tif"), overwrite = TRUE)
    ndvi_max  <- ndvi_quant[[2]]
    writeRaster(ndvi_max, paste0(ndvi_output, "ndvi_2016-2023_", str_pad(m, 2, pad = "0", side = "left"), "_max_0.975.tif"), overwrite = TRUE)

    rm(ndvi_stk)

    # NDVI fused with ubESTARFM.
    ndvi_ub_stk   <- rast(chosen_ndvi_ub_fl)
    ndvi_ub_quant <- quantile(ndvi_ub_stk, probs = c(0.025, 0.975), na.rm = TRUE)

    ndvi_ub_min  <- ndvi_ub_quant[[1]]
    writeRaster(ndvi_ub_min, paste0(ndvi_ub_output, "ndvi_ub_2016-2023_", str_pad(m, 2, pad = "0", side = "left"), "_min_0.025.tif"), overwrite = TRUE)
    ndvi_ub_max  <- ndvi_ub_quant[[2]]
    writeRaster(ndvi_ub_max, paste0(ndvi_ub_output, "ndvi_ub_2016-2023_", str_pad(m, 2, pad = "0", side = "left"), "_max_0.975.tif"), overwrite = TRUE)
  }

  if (i == 12) {
    # Yanco also has daily 100 m soil moisture upscaled from in-situ sensors, which is used for an index
    # that does not depend on S-GRAFS. These data end in 2021.
    sm_fl <- list.files(path2upscale, full.names = TRUE)

    for (m in 1:12) {
      month_idx     <- which(format(DOI, "%m") == str_pad(m, 2, pad = "0", side = "left"))
      chosen_DOI    <- DOI[month_idx]

      sm_select_idx <- as.Date(str_sub(sm_fl, -12, -5), "%Y%m%d") %in% chosen_DOI
      chosen_sm_fl  <- sm_fl[sm_select_idx]

      sm_output <- paste0(out_path, sitename, "/sm_upscaled/")
      if (!dir.exists(sm_output)) {
        dir.create(sm_output, recursive = TRUE)
      }

      sm_stk   <- rast(chosen_sm_fl)
      sm_quant <- quantile(sm_stk, probs = c(0.025, 0.975), na.rm = TRUE)

      sm_min   <- sm_quant[[1]]
      writeRaster(sm_min, paste0(sm_output, "sm_2016-2021_", str_pad(m, 2, pad = "0", side = "left"), "_min_0.025.tif"), overwrite = TRUE)
      sm_max   <- sm_quant[[2]]
      writeRaster(sm_max, paste0(sm_output, "sm_2016-2021_", str_pad(m, 2, pad = "0", side = "left"), "_max_0.975.tif"), overwrite = TRUE)
    }
  }
}
