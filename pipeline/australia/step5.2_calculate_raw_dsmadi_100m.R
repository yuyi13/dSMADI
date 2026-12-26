#!/usr/bin/env Rscript
# Script: step5.2_calculate_raw_dsmadi_100m.R
# Objective: Calculate the raw daily 100 m dSMADI for the 12 tiles from the condition indices.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2025-07-24
# Inputs: Daily rSMCI (S-GRAFS), rTCI and VCI (ubESTARFM) of step 4.2.
# Outputs: <store>/4_smadi_local_100m/S-GRAFS/raw/ubestarfm/<site>/SMADI_raw_ubESTARFM_100m_<yyyymmdd>.tif
# Usage: Rscript pipeline/australia/step5.2_calculate_raw_dsmadi_100m.R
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

path2ci  <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/4_multi_ci_local/"
out_path <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_local_100m/S-GRAFS/"

if (!dir.exists(out_path)) {
  dir.create(out_path, recursive = TRUE)
}

foreach (i = seq_len(nrow(site_df)), .packages = c("terra", "ncdf4")) %dopar% {
  site_df  <- read.csv("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv")
  sitename <- site_df$sitename[i]
  print(paste0("Processing site: ", sitename))

  DOI <- seq(as.Date("2016-01-01"), as.Date("2024-01-14"), by = "day")

  # Empty map for days on which an input is missing.
  roi_100m   <- rast(ext(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i]), res = 0.001, crs = "EPSG:4326")
  roi_100m[] <- NA

  raw_output <- paste0(out_path, "raw/ubestarfm/", sitename, "/")
  if (!dir.exists(raw_output)) {
    dir.create(raw_output, recursive = TRUE)
  }

  for (k in seq_along(DOI)) {
    # Soil moisture (S-GRAFS) and temperature of the day, and the vegetation of 14 days later, because
    # vegetation responds to drought with a delay.
    rsmci_file <- paste0(path2ci, sitename, "/rsmci_grafs/daily/rSMCI_S-GRAFS_1km_", format(DOI[k], "%Y%m%d.tif"))
    rtci_file  <- paste0(path2ci, sitename, "/rtci/daily/rTCI_ubESTARFM_100m_", format(DOI[k], "%Y%m%d.tif"))
    vci_ub_lag <- paste0(path2ci, sitename, "/vci_ub/daily/VCI_ubESTARFM_100m_", format(DOI[k + 14], "%Y%m%d.tif"))

    raw_smadi_file <- paste0(raw_output, "SMADI_raw_ubESTARFM_100m_", format(DOI[k], "%Y%m%d"), ".tif")

    if (file.exists(rsmci_file) & file.exists(rtci_file) & file.exists(vci_ub_lag)) {
      rsmci      <- rast(rsmci_file)
      rtci       <- rast(rtci_file)
      vci_ub_lag <- rast(vci_ub_lag)

      # The raw index is high when the soil is dry, the surface is hot and the vegetation is sparse
      # for the time of the year. Step 5.3 puts it on the logarithmic scale.
      smadi_raw        <- rsmci * rtci / vci_ub_lag
      names(smadi_raw) <- "SMADI_raw"

      # A safeguard: the limits of the condition indices exclude negative values.
      smadi_raw[smadi_raw < 0] <- NA

      writeRaster(smadi_raw, raw_smadi_file, overwrite = TRUE)
    } else {
      writeRaster(roi_100m, raw_smadi_file, overwrite = TRUE)
    }
  }
}
