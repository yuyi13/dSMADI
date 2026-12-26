#!/usr/bin/env Rscript
# Script: step1.1_look_up_emissivity.R
# Objective: Add the monthly broadband land surface emissivity of each flux tower to the site table, for the calculation of in-situ land surface temperature.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2025-09-02
# Inputs: Site table <store>/0_code/0_study_sites.csv; monthly broadband emissivity climatology (2003-2016) of the University of Wisconsin Baseline Fit Emissivity Database.
# Outputs: Columns 13 to 24 of the site table (January to December), written back into the same file.
# Usage: Rscript scripts/analysis/step1.1_look_up_emissivity.R
# Dependencies: R package terra

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

library(terra)

# Read the site table and reserve columns 13 to 24 for the 12 monthly emissivity values.
site_file <- paste0("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv")
site_df   <- read.csv(site_file)
site_df[, 13:24] <- NA

# Broadband (all-band average) emissivity from the University of Wisconsin, one climatological
# GeoTIFF per calendar month.
path2emis <- "/datasets/work/d61-af-soilmoisture/work/EO_collections/UW-Madison/BaselineFitEmis/broadband_climatology/"

emis_month <- seq(as.Date("2000-01-01"), as.Date("2000-12-01"), by = "month")

# Sample each monthly map at every tower.
for (m in seq_along(emis_month)) {

  mm <- format(emis_month[m], "%m")
  emis_file <- paste0(path2emis, "global_emis_broadband_2003-2016_", mm, "_climatology.tif")

  e_rst <- rast(emis_file)

  for (i in seq_len(nrow(site_df))) {

    emis_val         <- extract(e_rst, cbind(site_df$lon[i], site_df$lat[i]))
    site_df[i, m + 12] <- emis_val
  }

  print(paste0("Finish for month ", mm))
}

# Round to five decimal places and overwrite the site table.
site_df[, 13:24] <- round(site_df[, 13:24], 5)
write.table(site_df, site_file, sep = ",", row.names = FALSE, quote = FALSE)
