#!/usr/bin/env Rscript
# Script: step1.4_normalise_tower_series.R
# Objective: Calculate the condition indices of the tower reference (rSMCI, rTCI and VCI) from the extracted series, normalised by calendar month.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2024-11-17
# Inputs: Site table; <store>/4_smadi_extracted/in_situ/extracted/<sitename>_extracted_data.csv (step 1.2).
# Outputs: <store>/4_smadi_extracted/in_situ/ci/<sitename>_ci_in_situ.csv
# Usage: Rscript scripts/analysis/step1.4_normalise_tower_series.R
# Dependencies: R packages terra, stringr

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

library(terra)
library(stringr)

# Site table, input folder and output folder.
site_df <- read.csv("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv")

path2in_situ <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_extracted/in_situ/extracted/"
out_path     <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_extracted/in_situ/ci/"

if (!dir.exists(out_path)) {
  dir.create(out_path, recursive = TRUE)
}

# Read the series of one site; -9999 marks missing values.
for (i in seq_len(nrow(site_df))) {

  sitename <- site_df$sitename[i]

  cat("Processing ", sitename, " ...\n")

  smadi_df <- read.csv(paste0(path2in_situ, sitename, "_extracted_data.csv"))
  time_utc <- as.POSIXct(smadi_df$time_utc, format = "%Y-%m-%d %H:%M", tz = "UTC")
  smadi_df[smadi_df == -9999] <- NA

  # Output table with the soil moisture, temperature and two vegetation indices.
  ci_df    <- data.frame(matrix(nrow = nrow(smadi_df), ncol = 5))
  colnames(ci_df) <- c("time_utc", "rsmci", "rtci", "vci", "vci_ub")
  ci_df$time_utc  <- smadi_df$time_utc

  # Bounds are the 2.5th and 97.5th percentiles of all values of the same calendar month (Eq. 5 of
  # the paper), and the indices are limited to 0.025 to 0.975.
  for (m in 1:12) {

    month_idx <- which(format(time_utc, "%m") == str_pad(m, 2, pad = "0", side = "left"))

    # Reversed soil moisture condition index: high values mean dry soil.
    sm_doi    <- smadi_df$sm_in_situ[month_idx]
    sm_max    <- quantile(sm_doi, probs = 0.975, na.rm = TRUE)
    sm_min    <- quantile(sm_doi, probs = 0.025, na.rm = TRUE)
    rsmci_doi <- (sm_max - sm_doi) / (sm_max - sm_min)
    rsmci_doi[rsmci_doi < 0.025] <- 0.025
    rsmci_doi[rsmci_doi > 0.975] <- 0.975

    # Reversed temperature condition index: high values mean a warm surface.
    lst_doi   <- smadi_df$lst_in_situ[month_idx]
    lst_max   <- quantile(lst_doi, probs = 0.975, na.rm = TRUE)
    lst_min   <- quantile(lst_doi, probs = 0.025, na.rm = TRUE)
    rtci_doi  <- (lst_doi - lst_min) / (lst_max - lst_min)
    rtci_doi[rtci_doi < 0.025] <- 0.025
    rtci_doi[rtci_doi > 0.975] <- 0.975

    # Vegetation condition index from the MODIS NBAR NDVI.
    ndvi_doi  <- smadi_df$ndvi_nbar[month_idx]
    ndvi_max  <- quantile(ndvi_doi, probs = 0.975, na.rm = TRUE)
    ndvi_min  <- quantile(ndvi_doi, probs = 0.025, na.rm = TRUE)
    vci_doi   <- (ndvi_doi - ndvi_min) / (ndvi_max - ndvi_min)
    vci_doi[vci_doi < 0.025] <- 0.025
    vci_doi[vci_doi > 0.975] <- 0.975

    # Vegetation condition index from the ubESTARFM 100 m NDVI.
    ndvi_ub_doi <- smadi_df$ndvi_ub_100m[month_idx]
    ndvi_ub_max <- quantile(ndvi_ub_doi, probs = 0.975, na.rm = TRUE)
    ndvi_ub_min <- quantile(ndvi_ub_doi, probs = 0.025, na.rm = TRUE)
    vci_ub_doi  <- (ndvi_ub_doi - ndvi_ub_min) / (ndvi_ub_max - ndvi_ub_min)
    vci_ub_doi[vci_ub_doi < 0.025] <- 0.025
    vci_ub_doi[vci_ub_doi > 0.975] <- 0.975

    # Store the values of this month, rounded to three decimal places.
    ci_df$rsmci[month_idx]    <- round(rsmci_doi, 3)
    ci_df$rtci[month_idx]     <- round(rtci_doi, 3)
    ci_df$vci[month_idx]      <- round(vci_doi, 3)
    ci_df$vci_ub[month_idx]   <- round(vci_ub_doi, 3)
  }

  # Write one table per site.
  ofile <- paste0(out_path, sitename, "_ci_in_situ.csv")
  write.table(ci_df, ofile, row.names = FALSE, sep = ",", quote = FALSE)
}
