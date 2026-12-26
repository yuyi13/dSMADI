#!/usr/bin/env Rscript
# Script: step3.2_fuse_ndvi_ubestarfm.R
# Objective: Fuse MODIS and Landsat NDVI to daily 100 m NDVI of one tile with ubESTARFM.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: Unknown
# Inputs: Gap-filled Landsat NDVI (step 1.5) and MODIS NDVI (step 2.2) for the image pairs; masked Landsat NDVI (step 1.4) to choose clear pairs.
# Outputs: <store>/3_downscaled_ndvi_ubestarfm/<site>/ubESTARFM_NDVI_NBAR_100m_<yyyymmdd>.tif
# Usage: Rscript pipeline/australia/step3.2_fuse_ndvi_ubestarfm.R <site number 1-12>
# Dependencies: R packages terra, raster, stringr, datetimeutils, foreach, doParallel; ubESTARFM (https://github.com/yuyi13/ubESTARFM)

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

# ubESTARFM is published at https://github.com/yuyi13/ubESTARFM; its parallel version uses the
# cluster registered below.
source("/datasets/work/d61-af-soilmoisture/work/users/yu/git_repo/ubESTARFM/0_algorithm/ubESTARFM.R")
library(raster)
library(terra)
library(stringr)
library(datetimeutils)
library(foreach)
library(doParallel)

# The site table gives the name, extent and Landsat path and row of the 12 tiles.
site_df <- read.csv("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv")

# The fusion divides the tile into patches of 200 by 200 pixels, 25 in all, and runs them in parallel.
cl <- makeCluster(25)
registerDoParallel(cl)

# The command line gives the site number, so that the 12 tiles can run as separate jobs.
args <- commandArgs(trailingOnly = TRUE)
k    <- as.numeric(args[1])

# The method "zero bias" is ubESTARFM. In each moving window it shifts the fine values to the mean of
# the coarse values, which removes the local bias between the two sensors.
method <- "zero bias"

# Coarse images: MODIS NDVI. The daily NBAR product draws on 16 days of observations, so it needs no
# gap filling.
mdis_masked <- paste0("/datasets/work/d61-af-soilmoisture/work/agri_drought/2_modis_ndvi_nbar/", site_df$sitename[k], "/")

# Fine images: masked and gap-filled Landsat NDVI.
landsat_masked <- paste0("/datasets/work/d61-af-soilmoisture/work/agri_drought/gadi_data/1_landsat_ndvi_masked/", site_df$sitename[k], "/")
landsat_interp <- paste0("/datasets/work/d61-af-soilmoisture/work/agri_drought/gadi_data/1_landsat_ndvi_interp/", site_df$sitename[k], "/")

# Folders for the output and for the temporary files of the fusion.
out_dir  <- paste0("/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_ndvi_ubestarfm/", site_df$sitename[k], "/")
tmp_path <- paste0("/scratch3/yu071/tmp/ndvi/", site_df$sitename[k], "/ubESTARFM/")

if (!dir.exists(tmp_path)) {
  dir.create(tmp_path, recursive = TRUE)
}
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

# Order the scenes of Landsat 8 and 9 by date.
train_lsat <- list.files(landsat_masked, full.names = TRUE)
lsat_time  <- as.POSIXct(str_sub(train_lsat, -12, -5), format = "%Y%m%d", tz = "UTC")
train_lsat_ordered <- train_lsat[order(lsat_time)]
lsat_time_ordered  <- lsat_time[order(lsat_time)]

# Choose the image pairs in two steps. First, keep Landsat scenes of the study period whose file is
# larger than 2.5 MB, which leaves out scenes that are mostly cloudy or cover little of the tile.
valid_idx  <- which(file.info(train_lsat_ordered)$size > 2.5e6 &
  lsat_time_ordered >= as.POSIXct("2015-08-01", tz = "UTC") &
  lsat_time_ordered < as.POSIXct("2024-03-31", tz = "UTC"))

# Second, keep the days on which the MODIS image has valid values in more than 660,000 of the one
# million pixels.
mdis_files <- paste0(mdis_masked, format(lsat_time_ordered[valid_idx], "MCD43A4_NDVI_NBAR_%Y%m%d.tif"))
mdis_stk   <- rast(mdis_files)

clear_idx  <- c()
for (i in seq_len(nlyr(mdis_stk))) {
  rst_pixel <- as.vector(mdis_stk[[i]])

  if (length(na.omit(rst_pixel)) > 6.6e5) {
    print(paste0("this scene is near clear: ", mdis_files[i]))
    clear_idx <- c(clear_idx, i)
  }
}

valid_idx <- valid_idx[clear_idx]

# The pairs use the gap-filled Landsat images, because the fusion needs complete images.
chosen_lsat <- paste0(landsat_interp, format(lsat_time_ordered[valid_idx], "Landsat_NDVI_NBAR_interp_%Y%m%d.tif"))
chosen_mdis <- paste0(mdis_masked, format(lsat_time_ordered[valid_idx], "MCD43A4_NDVI_NBAR_%Y%m%d.tif"))

# The daily MODIS images are the input for the prediction.
pred_mdis_day <- list.files(mdis_masked, pattern = "MCD43A4_NDVI_NBAR")
pred_mdis_day_fullname <- list.files(mdis_masked, pattern = "MCD43A4_NDVI_NBAR", full.names = TRUE)

# Names and times of the output files, one for each MODIS image.
out_name  <- paste0(out_dir, str_replace(pred_mdis_day, "MCD43A4_NDVI_NBAR", "ubESTARFM_NDVI_NBAR_100m"))
pred_time <- as.POSIXct(str_sub(pred_mdis_day, -12, -5), format = "%Y%m%d", tz = "UTC")

# Each pair of neighbouring image dates serves all days from the first date up to the day before the
# second one.
print("start to perform the spatiotemporal fusion")
for (t in 1:(length(chosen_lsat) - 1)) {
  l_pair <- chosen_lsat[c(t, t + 1)]
  m_pair <- chosen_mdis[c(t, t + 1)]

  print(list(l_pair, m_pair))

  # Days between the two dates of the pair.
  pred_idx <- which(pred_time >= lsat_time_ordered[valid_idx[t]] & pred_time < lsat_time_ordered[valid_idx[t + 1]])

  for (tt in seq_along(pred_idx)) {
    # Search window of 25 pixels, valid range of -1 to 1 and patches of 200 pixels.
    fused_rst <- ubESTARFM(w = 25, DN_min = -1, DN_max = 1, patch_long = 200,
      tmp_path = tmp_path, out_path = out_name[pred_idx][tt], method = method,
      rst_fine1 = raster(l_pair[1]), rst_fine2 = raster(l_pair[2]), rst_coarse1 = raster(m_pair[1]),
      rst_coarse2 = raster(m_pair[2]), rst_coarse0 = raster(pred_mdis_day_fullname[pred_idx][tt]))

    # Pixels without a MODIS value stay empty.
    mdis_mask_rst    <- raster(pred_mdis_day_fullname[pred_idx][tt])
    fused_masked_rst <- mask(fused_rst, mask = mdis_mask_rst, filename = out_name[pred_idx][tt], overwrite = TRUE)
  }
}
