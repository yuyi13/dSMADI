#!/usr/bin/env Rscript
# Script: step2.1_process_ecostress_esi.R
# Objective: Mosaic the clear ECOSTRESS evaporative stress index (ESI) scenes of each day and resample them to the 100 m grid of each tower tile.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2025-07-04
# Inputs: ECOSTRESS L4T ESI (Collection 2) ESI and cloud GeoTIFFs, July 2018 to December 2023; site table <store>/0_code/0_study_sites.csv.
# Outputs: <store>/6_processed_esi/<sitename>/ECOSTRESS_ESI_daily_<yyyymmdd>.tif
# Usage: Rscript scripts/analysis/step2.1_process_ecostress_esi.R
# Dependencies: R packages terra, lubridate, dplyr, foreach, doParallel

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

library(terra)
library(lubridate)
library(dplyr)
library(foreach)
library(doParallel)

# Process the sites in parallel.
cl <- makeCluster(12)
registerDoParallel(cl)

# Downloaded scenes (one folder per site), output folder and site table.
data_dir <- "/datasets/work/d61-af-soilmoisture/work/EO_collections/ECOSTRESS/ECO_L4T_ESI.002/downloads"
output_dir <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/6_processed_esi"
sites_file <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv"

# Date of a scene from the yyyymmdd stamp in its file name.
extract_date_from_filename <- function(filename) {
  # Extract date pattern YYYYMMDD from filename
  date_match <- regmatches(filename, regexpr("\\d{8}T", filename))
  if (length(date_match) > 0) {
    date_str <- substr(date_match, 1, 8)
    return(as.Date(date_str, format = "%Y%m%d"))
  }
  return(NA)
}

# Percentage of cloudy pixels in a cloud mask; a missing or unreadable mask counts as fully cloudy.
calculate_cloud_percentage <- function(cloud_file) {
  if (!file.exists(cloud_file)) {
    return(100)  # Assume 100% cloud if the file does not exist
  }

  tryCatch(
    {
      cloud_raster <- rast(cloud_file)
      total_pixels <- ncell(cloud_raster)
      cloud_pixels <- sum(values(cloud_raster), na.rm = TRUE)
      cloud_percentage <- (cloud_pixels / total_pixels) * 100
      return(cloud_percentage)
    },
    error = function(e) {
      return(100)  # Return 100% cloud on error
    })
}

# All files of one site and date.
find_files_for_date <- function(site_data_dir, target_date, file_pattern = "ECOv002_L4T_ESI") {
  date_str <- format(target_date, "%Y%m%d")
  all_files <- list.files(site_data_dir, pattern = paste0(file_pattern, ".*", date_str), full.names = TRUE)
  return(all_files)
}

# ESI file that belongs to a cloud mask.
get_esi_from_cloud <- function(cloud_file) {
  esi_file <- gsub("_cloud\\.tif$", "_ESI.tif", cloud_file)
  return(esi_file)
}

# Build the daily 100 m ESI series of one site; scenes with 20 per cent cloud or more are rejected.
process_site <- function(site_info, data_dir, output_dir, start_date, end_date, cloud_threshold = 20) {
  sitename <- site_info$sitename
  xmn <- site_info$xmn
  xmx <- site_info$xmx
  ymn <- site_info$ymn
  ymx <- site_info$ymx

  cat("Processing site:", sitename, "\n")

  site_data_dir <- file.path(data_dir, sitename)

  # Create output directory for site
  site_output_dir <- file.path(output_dir, sitename)
  if (!dir.exists(site_output_dir)) {
    dir.create(site_output_dir, recursive = TRUE)
  }

  # Date sequence
  date_seq <- seq(from = start_date, to = end_date, by = "day")

  processed_count <- 0

  for (current_date in date_seq) {
    target_date <- as.Date(current_date, origin = "1970-01-01")

    # Find all files for this date
    cloud_files <- find_files_for_date(site_data_dir, target_date)
    cloud_files <- cloud_files[grepl("_cloud\\.tif$", cloud_files)]

    if (length(cloud_files) == 0) {
      next  # No files for this date
    }

    # Check cloud coverage and filter files
    valid_esi_files <- c()

    for (cloud_file in cloud_files) {
      cloud_pct <- calculate_cloud_percentage(cloud_file)

      if (cloud_pct < cloud_threshold) {
        esi_file <- get_esi_from_cloud(cloud_file)
        if (file.exists(esi_file)) {
          valid_esi_files <- c(valid_esi_files, esi_file)
        }
      }
    }

    if (length(valid_esi_files) == 0) {
      next  # No valid ESI files for this date
    }

    # Average the accepted scenes of the day where they overlap.
    tryCatch(
      {
        esi_rasters <- list()

        for (i in seq_along(valid_esi_files)) {
          esi_rast <- rast(valid_esi_files[i])
          esi_rasters[[i]] <- esi_rast
        }

        if (length(esi_rasters) == 1) {
          mosaic_raster <- esi_rasters[[1]]
        } else {
          rast_collection <- sprc(esi_rasters)
          mosaic_raster <- mosaic(rast_collection, fun = "mean")
        }

        # Resample the mosaic by nearest neighbour to the 0.001 degree (about 100 m) grid of the
        # tile.
        target_extent <- ext(xmn, xmx, ymn, ymx)

        target_crs <- "EPSG:4326"

        # Create template raster for reprojection
        template_raster <- rast(target_extent, resolution = 0.001, crs = target_crs)

        # Reproject and resample to 100m resolution
        reprojected_raster <- project(mosaic_raster, template_raster, method = "near")

        # Create output filename
        date_str <- format(target_date, "%Y%m%d")
        output_filename <- file.path(site_output_dir, paste0("ECOSTRESS_ESI_daily_", date_str, ".tif"))

        writeRaster(reprojected_raster, output_filename, overwrite = TRUE)

        processed_count <- processed_count + 1

        if (processed_count %% 10 == 0) {
          cat("  Processed", processed_count, "days for", sitename, "\n")
        }

      },
      error = function(e) {
        cat("  Error processing", format(target_date, "%Y-%m-%d"), "for", sitename, ":", e$message, "\n")
      })
  }

  cat("Completed site:", sitename, "- Processed", processed_count, "days\n\n")
  return(processed_count)
}

# Settings and the loop over sites.
main_processing <- function() {
  # Create output directory
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }

  # Read study sites
  if (!file.exists(sites_file)) {
    stop("Study sites file not found: ", sites_file)
  }

  sites_data <- read.csv(sites_file)

  # Define date range
  start_date <- as.Date("2018-07-01")
  end_date <- as.Date("2023-12-31")

  # Cloud threshold (percentage)
  cloud_threshold <- 20

  cat("Starting ECOSTRESS ESI processing\n")
  cat("Date range:", format(start_date), "to", format(end_date), "\n")
  cat("Cloud threshold:", cloud_threshold, "%\n")
  cat("Number of sites:", nrow(sites_data), "\n\n")

  # Process each site
  total_processed <- 0

  foreach (i = seq_len(nrow(sites_data)),
    .packages = c("terra", "lubridate", "dplyr"),
    .export = c("process_site", "extract_date_from_filename", "calculate_cloud_percentage",
      "find_files_for_date", "get_esi_from_cloud", "data_dir", "output_dir",
      "start_date", "end_date", "cloud_threshold")) %dopar% {

    site_info <- sites_data[i, ]
    processed_count <- process_site(site_info, data_dir, output_dir, start_date, end_date, cloud_threshold)
    total_processed <- total_processed + processed_count
  }

  cat("Processing completed!\n")
  cat("Output directory:", output_dir, "\n")
}

# Run the processing.
main_processing()
