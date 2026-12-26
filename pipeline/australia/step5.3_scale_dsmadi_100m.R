#!/usr/bin/env Rscript
# Script: step5.3_scale_dsmadi_100m.R
# Objective: Put the raw daily 100 m dSMADI on the logarithmic scale.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2025-07-25
# Inputs: Raw daily dSMADI of step 5.2.
# Outputs: <store>/4_smadi_local_logScaling/S-GRAFS/daily/ubestarfm/<site>/SMADI_ubESTARFM_100m_<yyyymmdd>.tif
# Usage: Rscript pipeline/australia/step5.3_scale_dsmadi_100m.R
# Dependencies: R packages terra, ncdf4, foreach, doParallel

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

library(terra)
library(foreach)
library(doParallel)

# One worker per tile.
cl <- makeCluster(12)
registerDoParallel(cl)

# The site table gives the name, extent and Landsat path and row of the 12 tiles.
site_df <- read.csv("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv")

# The folder of the raw index was renamed after step 5.2.
raw_input_path <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_local_whisker/S-GRAFS/raw/ubestarfm/"
out_path       <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_local_logScaling/S-GRAFS/"

if (!dir.exists(out_path)) {
  dir.create(out_path, recursive = TRUE)
}

# The ratio of the condition indices is strongly skewed. The logarithm with base 40 puts it on a scale
# from 0 to 1, because the limits of the condition indices keep the ratio below 39.
apply_log_scaling <- function(raw_raster) {
  scaled <- log(raw_raster + 1, base = 40)

  # A safeguard: the logarithm of a positive number is always finite.
  scaled[is.infinite(scaled)] <- NA
  scaled[is.nan(scaled)]      <- NA

  return(scaled)
}

foreach (i = seq_len(nrow(site_df)), .packages = c("terra", "ncdf4")) %dopar% {
  site_df  <- read.csv("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv")
  sitename <- site_df$sitename[i]
  print(paste0("Processing site: ", sitename))

  DOI <- seq(as.Date("2016-01-01"), as.Date("2024-01-14"), by = "day")

  # Empty map for days without a raw index.
  roi_100m   <- rast(ext(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i]), res = 0.001, crs = "EPSG:4326")
  roi_100m[] <- NA

  raw_input    <- paste0(raw_input_path, sitename, "/")
  final_output <- paste0(out_path, "daily/ubestarfm/", sitename, "/")

  if (!dir.exists(final_output)) {
    dir.create(final_output, recursive = TRUE)
  }

  print(paste0("Applying logarithmic scaling for ", sitename))

  for (k in seq_along(DOI)) {
    raw_smadi_file   <- paste0(raw_input, "SMADI_raw_ubESTARFM_100m_", format(DOI[k], "%Y%m%d"), ".tif")
    final_smadi_file <- paste0(final_output, "SMADI_ubESTARFM_100m_", format(DOI[k], "%Y%m%d"), ".tif")

    if (file.exists(raw_smadi_file)) {
      raw_smadi <- rast(raw_smadi_file)

      scaled_smadi        <- apply_log_scaling(raw_smadi)
      names(scaled_smadi) <- "SMADI"

      writeRaster(scaled_smadi, final_smadi_file, overwrite = TRUE)
    } else {
      writeRaster(roi_100m, final_smadi_file, overwrite = TRUE)
    }
  }

  print(paste0("Completed logarithmic scaling for ", sitename))
}
