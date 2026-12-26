#!/usr/bin/env Rscript
# Script: step1.2_extract_tower_series.R
# Objective: Extract, at each OzFlux tower and Himawari overpass time, the in-situ land surface temperature and soil moisture and the pixel values of the satellite inputs and of SMADI and dSMADI.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2025-09-04
# Inputs: Site table; OzFlux Level 3 files; masked Himawari LST; MCD43A4 NDVI; fused 100 m LST and NDVI (ESTARFM and ubESTARFM); daily 5 km SMADI and daily 100 m dSMADI.
# Outputs: <store>/4_smadi_extracted/in_situ/extracted/<sitename>_extracted_data.csv
# Usage: Rscript scripts/analysis/step1.2_extract_tower_series.R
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

site_df           <- read.csv("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv")

# Folders of the tower files, satellite inputs, indices and output.
path2flux         <- "/datasets/work/d61-af-soilmoisture/work/OzFlux/L3/"
path2lst_h8       <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/2_himawari_lst_masked/"
path2lst_100m     <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_lst/"
path2ndvi_nbar    <- "/datasets/work/d61-af-soilmoisture/work/MODIS_data/MCD43A4_BRDF/NDVI/"
path2ndvi_100m    <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_ndvi/"
path2ndvi_100m_ub <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_ndvi_ubestarfm/"
path2smadi_5km    <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/daily_logScaling/"
path2smadi_100m   <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_local_logScaling/S-GRAFS/daily/ubestarfm/" # unbiased version
out_path          <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_extracted/in_situ/extracted/"

if (!dir.exists(out_path)) {
  dir.create(out_path, recursive = TRUE)
}

# Columns of the output table: time of interest (TOI), upwelling and downwelling longwave radiation,
# emissivity, in-situ LST, in-situ surface soil moisture, Himawari LST (2 km), MODIS nadir-adjusted
# (NBAR) NDVI, fused LST and NDVI (100 m) and the two indices (5 km and 100 m).
foreach (i = seq_len(nrow(site_df)), .packages = c("terra", "ncdf4", "stringr", "lubridate")) %dopar% {

  sitename <- site_df$sitename[i]
  print(sitename)

  # The fourth site (Gatum Pasture) has one file per year, of which the first three (2017 to 2019)
  # are joined; the other sites have one Level 3 file.
  if (i == 4) { # Gatum Pasture

    fl <- list.files(paste0(path2flux, sitename), pattern = "L3.nc", full.names = TRUE)
    flux_time <- LW_u <- LW_d <- surface_sm <- NULL

    for (j in 1:3) { # only 2017-2019; three years

      nc_file           <- nc_open(fl[j])
      flux_time_single  <- ncvar_get(nc_file, "time")
      LW_u_single       <- ncvar_get(nc_file, "Flu")
      LW_d_single       <- ncvar_get(nc_file, "Fld")
      surface_sm_single <- ncvar_get(nc_file, "Sws")

      flux_time  <- c(flux_time, flux_time_single)
      LW_u       <- c(LW_u, LW_u_single)
      LW_d       <- c(LW_d, LW_d_single)
      surface_sm <- c(surface_sm, surface_sm_single)

      nc_close(nc_file)
    }

  } else { # the other sites

    nc_file    <- nc_open(paste0(path2flux, sitename, "_L3.nc"))
    flux_time  <- ncvar_get(nc_file, "time")
    LW_u       <- ncvar_get(nc_file, "Flu")
    LW_d       <- ncvar_get(nc_file, "Fld")
    surface_sm <- ncvar_get(nc_file, "Sws")

    nc_close(nc_file)
  }

  # Start the output table with its column names only; rows are appended below.
  ofile <- paste0(out_path, site_df$sitename[i], "_extracted_data.csv")
  basic <- data.frame(matrix(nrow = 0, ncol = 13))
  colnames(basic) <- c("time_utc", "LW_u", "LW_d", "emis", "lst_in_situ", "sm_in_situ",
    "lst_h8", "ndvi_nbar", "lst_100m", "ndvi_100m", "ndvi_ub_100m", "smadi_5km", "smadi_100m")
  write.table(basic, ofile, row.names = FALSE, sep = ",", quote = FALSE)

  # File times are days since 1800-01-01 in the standard time of the site.
  TZ           <- site_df$standard_timezone[i]
  local_time   <- as.POSIXct("1800-01-01, 00:00:00", tz = TZ) + seconds(flux_time * 3600 * 24)

  # Times of interest are the times of the masked Himawari LST files, which were chosen to coincide
  # with the Landsat overpass, between 2016 and 2023.
  lst_filename <- list.files(paste0(path2lst_h8, sitename), pattern = "AHI_ANU_LSTv1.4.1_cloudrm_")
  TOIs_lst     <- as.POSIXct(str_sub(lst_filename, -16, -4), format = "%Y%m%dT%H%M", tz = "GMT")
  time_idx     <- which(TOIs_lst >= as.POSIXct("2016-01-01 00:00", tz = TZ) & TOIs_lst <= as.POSIXct("2023-12-31 23:50", tz = TZ))
  TOIs         <- TOIs_lst[time_idx]

  for (k in seq_along(TOIs)) {
    # Emissivity of the calendar month, from the look-up columns of the site table.
    month_colval <- as.numeric(format(TOIs[k], "%m")) + 12
    emis_monthly <- site_df[i, month_colval]

    # Tower records within 10 minutes either side of the time of interest.
    timeInterval <- c(TOIs[k] - seconds(600), TOIs[k] + seconds(600)) # +-10-min window
    whichT       <- which(local_time >= timeInterval[1] & local_time <= timeInterval[2])

    if (length(whichT) == 0) {

      rad_u_TOI <- NA
      rad_d_TOI <- NA
      sm_TOI    <- NA

    } else {

      rad_u_TOI <- LW_u[whichT]
      rad_d_TOI <- LW_d[whichT]
      sm_TOI    <- surface_sm[whichT]
    }

    # In-situ LST from the longwave radiation balance with the Stefan-Boltzmann constant (Eq. 1 of
    # the paper).
    flux_ts       <- ((rad_u_TOI - (1 - emis_monthly) * rad_d_TOI) / (5.670374e-8 * emis_monthly))^(1 / 4)

    # Himawari LST and MODIS NDVI of the day.
    lst_file      <- list.files(paste0(path2lst_h8, sitename), pattern = format(TOIs[k], "AHI_ANU_LSTv1.4.1_cloudrm_%Y%m%d"), full.names = TRUE)
    ndvi_file     <- paste0(path2ndvi_nbar, format(TOIs[k], "%Y%m%d_MCD43A4_NDVI_AusSubset.tif"))

    # Fused 100 m LST and NDVI of the day.
    lst_100m      <- list.files(paste0(path2lst_100m, sitename), pattern = format(TOIs[k], "ubESTARFM_LST_100m_%Y%m%d"), full.names = TRUE)
    ndvi_100m     <- paste0(path2ndvi_100m, sitename, format(TOIs[k], "/ESTARFM_NDVI_NBAR_100m_%Y%m%d.tif"))
    ndvi_ub_100m  <- paste0(path2ndvi_100m_ub, sitename, format(TOIs[k], "/ubESTARFM_NDVI_NBAR_100m_%Y%m%d.tif"))

    # SMADI (5 km) and dSMADI (100 m) of the day.
    smadi_5km     <- paste0(path2smadi_5km, format(TOIs[k], "%Y%m%d_SMADI_SMAP+Himawari+MODIS_daily_5km_logScaling.nc"))
    smadi_100m    <- paste0(path2smadi_100m, sitename, format(TOIs[k], "/SMADI_ubESTARFM_100m_%Y%m%d.tif"))

    # Leave all satellite values missing when any of these files is absent; otherwise sample each
    # layer at the tower.
    if (length(lst_file) == 0   | !file.exists(ndvi_file) |
      length(lst_100m) == 0   | !file.exists(ndvi_100m) |
      !file.exists(smadi_5km) | !file.exists(smadi_100m)) {

      print(paste(" ---- No file for NDVI or SMADI at ", TOIs[k]))
      lst_h8_val       <- NA
      ndvi_nbar_val    <- NA
      lst_100m_val     <- NA
      ndvi_100m_val    <- NA
      ndvi_ub_100m_val <- NA
      smadi_5km_val    <- NA
      smadi_100m_val   <- NA

    } else {

      lst_h8_rst       <- rast(lst_file)
      ndvi_nbar_rst    <- rast(ndvi_file)
      lst_100m_rst     <- rast(lst_100m)
      ndvi_100m_rst    <- rast(ndvi_100m)
      ndvi_ub_100m_rst <- rast(ndvi_ub_100m)
      smadi_5km_rst    <- rast(smadi_5km)
      smadi_100m_rst   <- rast(smadi_100m)

      lst_h8_val       <- terra::extract(lst_h8_rst, site_df[i, c("lon", "lat")])
      ndvi_nbar_val    <- terra::extract(ndvi_nbar_rst, site_df[i, c("lon", "lat")])
      lst_100m_val     <- terra::extract(lst_100m_rst, site_df[i, c("lon", "lat")])
      ndvi_100m_val    <- terra::extract(ndvi_100m_rst, site_df[i, c("lon", "lat")])
      ndvi_ub_100m_val <- terra::extract(ndvi_ub_100m_rst, site_df[i, c("lon", "lat")])
      smadi_5km_val    <- terra::extract(smadi_5km_rst, site_df[i, c("lon", "lat")])
      smadi_100m_val   <- terra::extract(smadi_100m_rst, site_df[i, c("lon", "lat")])
    }

    # Append one row for this time; element 2 of each extraction is the pixel value.
    write.table(cbind(format(TOIs[k], "%Y-%m-%d %H:%M"),
      round(rad_u_TOI, 3), round(rad_d_TOI, 3), round(emis_monthly, 3),
      round(flux_ts, 3), round(sm_TOI, 3),
      round(lst_h8_val[2], 3), round(ndvi_nbar_val[2], 3),
      round(lst_100m_val[2], 3), round(ndvi_100m_val[2], 3), round(ndvi_ub_100m_val[2], 3),
      round(smadi_5km_val[2], 3), round(smadi_100m_val[2], 3)),
    ofile, quote = FALSE, row.names = FALSE, col.names = FALSE, sep = ",", append = TRUE)
  }
}
