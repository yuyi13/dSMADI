#!/usr/bin/env Rscript
# Script: step3.1_fuse_lst_ubestarfm.R
# Objective: Fuse Himawari and Landsat LST to daily 100 m LST of one tile with ubESTARFM.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: Unknown
# Inputs: Gap-filled Landsat LST (step 1.5) and Himawari LST (step 2.3) for the image pairs; masked versions of both to choose clear pairs.
# Outputs: <store>/3_downscaled_lst/<site>/ubESTARFM_LST_100m_<yyyymmddThhmm>.tif
# Usage: Rscript pipeline/australia/step3.1_fuse_lst_ubestarfm.R <site number 1-12>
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

# Coarse images: cropped and gap-filled Himawari LST.
hima_masked <- paste0("/datasets/work/d61-af-soilmoisture/work/agri_drought/2_himawari_lst_masked/", site_df$sitename[k], "/")
hima_interp <- paste0("/datasets/work/d61-af-soilmoisture/work/agri_drought/2_himawari_lst_interp/", site_df$sitename[k], "/")

# Fine images: masked and gap-filled Landsat LST.
landsat_masked <- paste0("/datasets/work/d61-af-soilmoisture/work/agri_drought/gadi_data/1_landsat_lst_masked_UTCtime/", site_df$sitename[k], "/")
landsat_interp <- paste0("/datasets/work/d61-af-soilmoisture/work/agri_drought/gadi_data/1_landsat_lst_interp/", site_df$sitename[k], "/")

# Folders for the output and for the temporary files of the fusion.
out_dir  <- paste0("/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_lst/", site_df$sitename[k], "/")
tmp_path <- paste0("/datasets/work/d61-af-soilmoisture/work/tmp/", site_df$sitename[k], "/ubESTARFM/")

if (!dir.exists(tmp_path)) {
  dir.create(tmp_path, recursive = TRUE)
}
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

# Order the scenes of Landsat 8 and 9 by date.
train_lsat <- list.files(landsat_masked, full.names = TRUE)
lsat_time  <- as.POSIXct(str_sub(train_lsat, -19, -5), format = "%Y%m%dT%H%M%S", tz = "UTC")
train_lsat_ordered <- train_lsat[order(lsat_time)]
lsat_time_ordered  <- lsat_time[order(lsat_time)]

# The Himawari files carry the 10-minute observation closest to the first Landsat overpass.
time_rounddown <- format(datetimeutils::roundPOSIXt(lsat_time_ordered, "10 min"), "%H%M")[1]
lsat_10min     <- as.POSIXct(paste0(str_sub(train_lsat_ordered, -19, -12), "T", time_rounddown), format = "%Y%m%dT%H%M", tz = "UTC")

# Choose the image pairs in two steps. First, keep Landsat scenes of the study period whose file is
# larger than 2.5 MB, which leaves out scenes that are mostly cloudy or cover little of the tile.
valid_idx  <- which(file.info(train_lsat_ordered)$size > 2.5e6 &
  lsat_time_ordered >= as.POSIXct("2015-08-01", tz = "UTC") &
  lsat_time_ordered < as.POSIXct("2024-02-29", tz = "UTC"))

# Second, keep the days on which the Himawari image has valid values in more than 660,000 of the one
# million pixels.
hima_files <- paste0(hima_masked, format(lsat_10min[valid_idx], "AHI_ANU_LSTv1.4.1_cloudrm_%Y%m%dT%H%M.nc"))
hima_stk   <- rast(hima_files)

clear_idx  <- c()
for (i in seq_len(nlyr(hima_stk))) {
  rst_pixel <- as.vector(hima_stk[[i]])

  if (length(na.omit(rst_pixel)) > 6.6e5) {
    print(paste0("this scene is near clear: ", hima_files[i]))
    clear_idx <- c(clear_idx, i)
  }
}

valid_idx <- valid_idx[clear_idx]

# The pairs use the gap-filled images, because the fusion needs complete images.
chosen_lsat <- paste0(landsat_interp, format(lsat_10min[valid_idx], "Landsat_LST_SW_interp_%Y%m%d.tif"))
chosen_hima <- paste0(hima_interp, format(lsat_10min[valid_idx], "AHI_ANU_LSTv1.4.1_interp_%Y%m%dT%H%M.nc"))

# The daily Himawari images are the input for the prediction.
pred_hima_day <- list.files(hima_interp, pattern = "AHI_ANU_LSTv1.4.1")
pred_hima_day_fullname <- list.files(hima_interp, pattern = "AHI_ANU_LSTv1.4.1", full.names = TRUE)

# Names and times of the output files, one for each Himawari image.
out_name  <- paste0(out_dir, str_replace(pred_hima_day, "AHI_ANU_", "ubESTARFM_"))
out_name  <- str_replace(out_name, "v1.4.1_interp", "_100m")
out_name  <- str_replace(out_name, ".nc$", ".tif")
pred_time <- as.POSIXct(str_sub(pred_hima_day, -16, -4), format = "%Y%m%dT%H%M", tz = "UTC")

# Each pair of neighbouring image dates serves all days from the first date up to the day before the
# second one.
print("start to perform the spatiotemporal fusion")
for (t in 1:(length(chosen_lsat) - 1)) {
  l_pair <- chosen_lsat[c(t, t + 1)]
  h_pair <- chosen_hima[c(t, t + 1)]

  print(list(l_pair, h_pair))

  # Days between the two dates of the pair.
  pred_idx <- which(pred_time >= lsat_10min[valid_idx[t]] & pred_time < lsat_10min[valid_idx[t + 1]])

  for (tt in seq_along(pred_idx)) {
    # Search window of 25 pixels, valid range of 250-350 K and patches of 200 pixels.
    fused_rst <- ubESTARFM(w = 25, DN_min = 250, DN_max = 350, patch_long = 200,
      tmp_path = tmp_path, out_path = out_name[pred_idx][tt], method = method,
      rst_fine1 = raster(l_pair[1]), rst_fine2 = raster(l_pair[2]), rst_coarse1 = raster(h_pair[1]),
      rst_coarse2 = raster(h_pair[2]), rst_coarse0 = raster(pred_hima_day_fullname[pred_idx][tt]))

    # Pixels without a Himawari value stay empty.
    hima_mask_rst    <- raster(pred_hima_day_fullname[pred_idx][tt])
    fused_masked_rst <- mask(fused_rst, mask = hima_mask_rst, filename = out_name[pred_idx][tt], overwrite = TRUE)
    file.remove(paste0(out_name[pred_idx][tt], ".aux.xml"))
  }
}
