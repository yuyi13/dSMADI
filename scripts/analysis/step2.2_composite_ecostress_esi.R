#!/usr/bin/env Rscript
# Script: step2.2_composite_ecostress_esi.R
# Objective: Composite the daily 100 m ECOSTRESS ESI of each tower tile into weekly and monthly medians.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2025-07-07
# Inputs: <store>/6_processed_esi/<sitename>/ (step 2.1); site table <store>/0_code/0_study_sites.csv.
# Outputs: <store>/7_esi_local/weekly/<sitename>/ and <store>/7_esi_local/monthly/<sitename>/ GeoTIFFs, 2016 to 2023.
# Usage: Rscript scripts/analysis/step2.2_composite_ecostress_esi.R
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

# Site table, daily ESI folder and the two output folders.
sites_file <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv"
input_dir  <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/6_processed_esi"

output_dir_weekly  <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/7_esi_local/weekly"
output_dir_monthly <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/7_esi_local/monthly"

# A raster of missing values on the grid of a reference file, so that every week and month has a
# file.
create_empty_raster <- function(reference_file) {
  if (file.exists(reference_file)) {
    ref_raster <- rast(reference_file)
    empty_raster <- ref_raster
    values(empty_raster) <- NA
    return(empty_raster)
  }
  return(NULL)
}

# Daily files that exist within a date range.
find_daily_files <- function(site_input_dir, start_date, end_date) {
  date_seq <- seq(from = start_date, to = end_date, by = "day")
  files <- c()

  for (date in date_seq) {
    target_date <- as.Date(date, origin = "1970-01-01")
    date_str <- format(target_date, "%Y%m%d")
    filename <- file.path(site_input_dir, paste0("ECOSTRESS_ESI_daily_", date_str, ".tif"))

    if (file.exists(filename)) {
      files <- c(files, filename)
    }
  }

  return(files)
}

# Median of the available days at each pixel; NULL when there are too few files or reading fails.
composite_rasters <- function(file_list, min_files = 1) {
  if (length(file_list) < min_files) {
    return(NULL)
  }

  tryCatch(
    {
      raster_list <- list()

      for (i in seq_along(file_list)) {
        raster_list[[i]] <- rast(file_list[i])
      }

      if (length(raster_list) == 1) {
        return(raster_list[[1]])
      } else {
        rast_collection <- rast(raster_list)
        composite_raster <- app(rast_collection, fun = quantile, probs = 0.50, na.rm = TRUE)
        return(composite_raster)
      }

    },
    error = function(e) {
      cat("    Error in compositing:", e$message, "\n")
      return(NULL)
    })
}

# Weekly composites, in seven-day steps from the start date.
process_weekly_composites <- function(site_info, input_dir, output_dir, start_date, end_date, min_files = 1) {
  sitename <- site_info$sitename

  cat("Processing weekly composites for site:", sitename, "\n")

  site_input_dir <- file.path(input_dir, sitename)
  site_output_dir <- file.path(output_dir, sitename)

  if (!dir.exists(site_input_dir)) {
    cat("  Input directory not found:", site_input_dir, "\n")
    return(0)
  }

  if (!dir.exists(site_output_dir)) {
    dir.create(site_output_dir, recursive = TRUE)
  }

  weekly_dates <- seq(from = start_date, to = end_date, by = "week")

  processed_count <- 0
  reference_file <- NULL

  all_files <- list.files(site_input_dir, pattern = "ECOSTRESS_ESI_daily_.*\\.tif$", full.names = TRUE)
  if (length(all_files) > 0) {
    reference_file <- all_files[1]
  }

  for (week_start in weekly_dates) {
    week_start_date <- as.Date(week_start, origin = "1970-01-01")
    week_end_date <- week_start_date + 6

    if (week_start_date > end_date) {
      break
    }

    if (week_end_date > end_date) {
      week_end_date <- end_date
    }

    weekly_files <- find_daily_files(site_input_dir, week_start_date, week_end_date)

    date_str <- format(week_start_date, "%Y%m%d")
    output_filename <- file.path(site_output_dir, paste0("ECOSTRESS_ESI_weekly_", date_str, ".tif"))

    if (length(weekly_files) >= min_files) {
      composite_raster <- composite_rasters(weekly_files, min_files)

      if (!is.null(composite_raster)) {
        writeRaster(composite_raster, output_filename, overwrite = TRUE)
        processed_count <- processed_count + 1
      } else {
        if (!is.null(reference_file)) {
          empty_raster <- create_empty_raster(reference_file)
          if (!is.null(empty_raster)) {
            writeRaster(empty_raster, output_filename, overwrite = TRUE)
          }
        }
      }
    } else {
      if (!is.null(reference_file)) {
        empty_raster <- create_empty_raster(reference_file)
        if (!is.null(empty_raster)) {
          writeRaster(empty_raster, output_filename, overwrite = TRUE)
        }
      }
    }

    if (processed_count %% 10 == 0 && processed_count > 0) {
      cat("  Processed", processed_count, "weeks for", sitename, "\n")
    }
  }

  cat("  Completed weekly processing for", sitename, "- Processed", processed_count, "weeks\n")
  return(processed_count)
}

# Calendar-month composites.
process_monthly_composites <- function(site_info, input_dir, output_dir, start_date, end_date, min_files = 1) {
  sitename <- site_info$sitename

  cat("Processing monthly composites for site:", sitename, "\n")

  site_input_dir <- file.path(input_dir, sitename)
  site_output_dir <- file.path(output_dir, sitename)

  if (!dir.exists(site_input_dir)) {
    cat("  Input directory not found:", site_input_dir, "\n")
    return(0)
  }

  if (!dir.exists(site_output_dir)) {
    dir.create(site_output_dir, recursive = TRUE)
  }

  monthly_dates <- seq(from = start_date, to = end_date, by = "month")

  processed_count <- 0
  reference_file <- NULL

  all_files <- list.files(site_input_dir, pattern = "ECOSTRESS_ESI_daily_.*\\.tif$", full.names = TRUE)
  if (length(all_files) > 0) {
    reference_file <- all_files[1]
  }

  for (month_start in monthly_dates) {
    month_start_date <- as.Date(month_start, origin = "1970-01-01")

    month_end_date <- ceiling_date(month_start_date, "month") - days(1)

    if (month_start_date > end_date) {
      break
    }

    if (month_end_date > end_date) {
      month_end_date <- end_date
    }

    monthly_files <- find_daily_files(site_input_dir, month_start_date, month_end_date)

    date_str <- format(month_start_date, "%Y%m")
    output_filename <- file.path(site_output_dir, paste0("ECOSTRESS_ESI_monthly_", date_str, ".tif"))

    if (length(monthly_files) >= min_files) {
      composite_raster <- composite_rasters(monthly_files, min_files)

      if (!is.null(composite_raster)) {
        writeRaster(composite_raster, output_filename, overwrite = TRUE)
        processed_count <- processed_count + 1
      } else {
        if (!is.null(reference_file)) {
          empty_raster <- create_empty_raster(reference_file)
          if (!is.null(empty_raster)) {
            writeRaster(empty_raster, output_filename, overwrite = TRUE)
          }
        }
      }
    } else {
      if (!is.null(reference_file)) {
        empty_raster <- create_empty_raster(reference_file)
        if (!is.null(empty_raster)) {
          writeRaster(empty_raster, output_filename, overwrite = TRUE)
        }
      }
    }

    if (processed_count %% 10 == 0 && processed_count > 0) {
      cat("  Processed", processed_count, "months for", sitename, "\n")
    }
  }

  cat("  Completed monthly processing for", sitename, "- Processed", processed_count, "months\n")
  return(processed_count)
}

# Settings and the two passes over the sites.
main_compositing <- function() {
  if (!dir.exists(output_dir_weekly)) {
    dir.create(output_dir_weekly, recursive = TRUE)
  }

  if (!dir.exists(output_dir_monthly)) {
    dir.create(output_dir_monthly, recursive = TRUE)
  }

  if (!file.exists(sites_file)) {
    stop("Study sites file not found: ", sites_file)
  }

  sites_data <- read.csv(sites_file)

  start_date <- as.Date("2016-01-01")
  end_date <- as.Date("2023-12-31")

  # A period needs at least two daily files; otherwise it is written as missing.
  min_files <- 2

  cat("Starting ECOSTRESS ESI compositing\n")
  cat("Date range:", format(start_date), "to", format(end_date), "\n")
  cat("Minimum files for compositing:", min_files, "\n")
  cat("Number of sites:", nrow(sites_data), "\n\n")

  cat("=== PROCESSING WEEKLY COMPOSITES ===\n")

  # Weekly pass.
  foreach (i = seq_len(nrow(sites_data)),
    .packages = c("terra", "lubridate", "dplyr"),
    .export = c("process_weekly_composites", "find_daily_files", "composite_rasters",
      "create_empty_raster", "input_dir", "output_dir_weekly",
      "start_date", "end_date", "min_files")) %dopar% {

    site_info <- sites_data[i, ]
    process_weekly_composites(site_info, input_dir, output_dir_weekly, start_date, end_date, min_files)
  }

  cat("\n=== PROCESSING MONTHLY COMPOSITES ===\n")

  # Monthly pass.
  foreach (i = seq_len(nrow(sites_data)),
    .packages = c("terra", "lubridate", "dplyr"),
    .export = c("process_monthly_composites", "find_daily_files", "composite_rasters",
      "create_empty_raster", "input_dir", "output_dir_monthly",
      "start_date", "end_date", "min_files")) %dopar% {

    site_info <- sites_data[i, ]
    process_monthly_composites(site_info, input_dir, output_dir_monthly, start_date, end_date, min_files)
  }

  cat("\nCompositing completed!\n")
  cat("Weekly output directory:", output_dir_weekly, "\n")
  cat("Monthly output directory:", output_dir_monthly, "\n")
}

# Run the compositing.
main_compositing()
