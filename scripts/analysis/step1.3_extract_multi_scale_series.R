#!/usr/bin/env Rscript
# Script: step1.3_extract_multi_scale_series.R
# Objective: Extract the condition indices and SMADI at each OzFlux tower pixel at 10 km, 5 km and 100 m, at the Himawari overpass times.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2024-11-17
# Inputs: Site table; masked Himawari LST (for the times); continental condition indices and daily 5 km SMADI; tile condition indices and daily 100 m dSMADI (ESTARFM and ubESTARFM).
# Outputs: <store>/4_smadi_extracted/multi_scale/<sitename>_extracted_data.csv
# Usage: Rscript scripts/analysis/step1.3_extract_multi_scale_series.R
# Dependencies: R packages terra, ncdf4, stringr, lubridate, foreach, doParallel

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

library(terra)
library(ncdf4)
library(stringr)
library(lubridate)
library(foreach)
library(doParallel)

# Process the sites in parallel.
cl <- makeCluster(12)
registerDoParallel(cl)

# Site table, input folders and output folder.
site_df         <- read.csv("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv")

path2lst_h8     <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/2_himawari_lst_masked/"
path2smadi_5km  <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/daily/"
path2smadi_100m <- "/scratch3/yu071/agri_drought/4_smadi_local_daily_100m/estarfm/"
path2smadi_ub   <- "/scratch3/yu071/agri_drought/4_smadi_local_daily_100m/ubestarfm/"
path2ci_aus     <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/"
path2ci_local   <- "/scratch3/yu071/agri_drought/4_multi_ci_local/"
out_path        <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_extracted/multi_scale/"

if (!dir.exists(out_path)) {
  dir.create(out_path, recursive = TRUE)
}

foreach (i = seq_len(nrow(site_df)), .packages = c("terra", "ncdf4", "stringr", "lubridate")) %dopar% {

  sitename <- site_df$sitename[i]
  print(sitename)

  # Start the output table with its column names only; rows are appended below. rSMCI, rTCI and VCI
  # are the reversed soil moisture, reversed temperature and vegetation condition indices.
  ofile <- paste0(out_path, site_df$sitename[i], "_extracted_data.csv")
  basic <- data.frame(matrix(nrow = 0, ncol = 10))
  colnames(basic) <- c("time_utc", "rsmci_10km", "rtci_5km", "vci_5km", "smadi_5km",
    "rtci_100m", "vci_100m", "vci_ub_100m", "smadi_100m", "smadi_ub_100m")
  write.table(basic, ofile, row.names = FALSE, sep = ",", quote = FALSE)

  TZ           <- site_df$standard_timezone[i]

  # Times of interest are the times of the masked Himawari LST files, between 2016 and 2023.
  lst_filename <- list.files(paste0(path2lst_h8, sitename), pattern = "AHI_ANU_LSTv1.4.1_cloudrm_")
  TOIs_lst     <- as.POSIXct(str_sub(lst_filename, -16, -4), format = "%Y%m%dT%H%M", tz = "GMT")
  time_idx     <- which(TOIs_lst >= as.POSIXct("2016-01-01 00:00", tz = TZ) & TOIs_lst <= as.POSIXct("2023-12-31 23:50", tz = TZ))
  TOIs         <- TOIs_lst[time_idx]

  # Continental 5 km grid onto which the 2 km rTCI and 500 m VCI are sampled by nearest neighbour.
  aus_5km  <- rast(ext(112, 154, -45, -10), res = 0.05, crs = "+proj=longlat +datum=WGS84")

  for (k in seq_along(TOIs)) {
    # Soil moisture index at the SMAP resolution.
    rsmci_10km    <- paste0(path2ci_aus, "rsmci/daily/", format(TOIs[k], "%Y%m%d_rSMCI_SMAP_daily_10km.tif"))

    # Thermal index at 2 km (Himawari) and 100 m (fused).
    rtci_2km      <- paste0(path2ci_aus, format(TOIs[k], "rtci/daily/%Y%m%d_rTCI_Himawari_daily_2km.tif"))
    rtci_100m     <- paste0(path2ci_local, sitename, format(TOIs[k], "/rtci/rTCI_ubESTARFM_100m_%Y%m%d.tif"))

    # Vegetation index at 500 m (MODIS), and 100 m from ESTARFM and ubESTARFM.
    vci_500m      <- paste0(path2ci_aus, format(TOIs[k], "vci/daily/%Y%m%d_VCI_MODIS_daily_500m.tif"))
    vci_100m      <- paste0(path2ci_local, sitename, format(TOIs[k], "/vci/VCI_ESTARFM_100m_%Y%m%d.tif"))
    vci_ub_100m   <- paste0(path2ci_local, sitename, format(TOIs[k], "/vci_ub/VCI_ubESTARFM_100m_%Y%m%d.tif"))

    # SMADI at 5 km and dSMADI at 100 m from the two fusion methods.
    smadi_5km     <- paste0(path2smadi_5km, format(TOIs[k], "%Y%m%d_SMADI_SMAP+MODIS+Himawari_daily_5km.nc"))
    smadi_100m    <- paste0(path2smadi_100m, sitename, format(TOIs[k], "/SMADI_ESTARFM_100m_%Y%m%d.tif"))
    smadi_ub_100m <- paste0(path2smadi_ub, sitename, format(TOIs[k], "/SMADI_ubESTARFM_100m_%Y%m%d.tif"))

    # Leave all values missing when a required file is absent; otherwise sample each layer at the
    # tower.
    if (!file.exists(rsmci_10km) | !file.exists(rtci_2km)  | !file.exists(rtci_100m) |
      !file.exists(vci_500m)  | !file.exists(vci_100m) |
      !file.exists(smadi_5km) | !file.exists(smadi_100m)) {

      print(paste(" ---- Missing some files at ", TOIs[k]))

      rsmci_10km_val    <- NA

      rtci_5km_val      <- NA
      vci_5km_val       <- NA
      smadi_5km_val     <- NA

      rtci_100m_val     <- NA
      vci_100m_val      <- NA
      vci_ub_100m_val   <- NA
      smadi_100m_val    <- NA
      smadi_ub_100m_val <- NA

    } else {

      rsmci_10km_rst    <- rast(rsmci_10km)
      rtci_2km_rst      <- rast(rtci_2km)
      rtci_5km_rst <- project(rtci_2km_rst, aus_5km, method = "near")
      vci_500m_rst      <- rast(vci_500m)
      vci_5km_rst <- project(vci_500m_rst, aus_5km, method = "near")
      smadi_5km_rst     <- rast(smadi_5km)
      rtci_100m_rst     <- rast(rtci_100m)
      vci_100m_rst      <- rast(vci_100m)
      vci_ub_100m_rst   <- rast(vci_ub_100m)
      smadi_100m_rst    <- rast(smadi_100m)
      smadi_ub_100m_rst <- rast(smadi_ub_100m)

      rsmci_10km_val    <- terra::extract(rsmci_10km_rst, site_df[i, c("lon", "lat")])
      rtci_5km_val      <- terra::extract(rtci_5km_rst, site_df[i, c("lon", "lat")])
      vci_5km_val       <- terra::extract(vci_5km_rst, site_df[i, c("lon", "lat")])
      smadi_5km_val     <- terra::extract(smadi_5km_rst, site_df[i, c("lon", "lat")])
      rtci_100m_val     <- terra::extract(rtci_100m_rst, site_df[i, c("lon", "lat")])
      vci_100m_val      <- terra::extract(vci_100m_rst, site_df[i, c("lon", "lat")])
      vci_ub_100m_val   <- terra::extract(vci_ub_100m_rst, site_df[i, c("lon", "lat")])
      smadi_100m_val    <- terra::extract(smadi_100m_rst, site_df[i, c("lon", "lat")])
      smadi_ub_100m_val <- terra::extract(smadi_ub_100m_rst, site_df[i, c("lon", "lat")])
    }

    # Append one row for this time.
    write.table(cbind(format(TOIs[k], "%Y-%m-%d %H:%M"),
      round(rsmci_10km_val[2], 3), round(rtci_5km_val[2], 3), round(vci_5km_val[2], 3), round(smadi_5km_val[2], 3),
      round(rtci_100m_val[2], 3), round(vci_100m_val[2], 3), round(vci_ub_100m_val[2], 3),
      round(smadi_100m_val[2], 3), round(smadi_ub_100m_val[2], 3)),
    ofile, quote = FALSE, row.names = FALSE, col.names = FALSE, sep = ",", append = TRUE)
  }
}
