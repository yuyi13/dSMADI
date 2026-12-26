#!/usr/bin/env Rscript
# Script: step1.5_extract_tower_pixel_series.R
# Objective: Extract the daily condition indices and inputs of SMADI and dSMADI at each OzFlux tower pixel for several spatial supports and input sources.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-04
# Inputs: Site index (1 to 12) as the first argument; daily rasters under <store> (1_multi_ci_aus, 4_multi_ci_local, 3_downscaled_lst, 3_downscaled_ndvi_ubestarfm, S-GRAFS, legacy_landsat_preprocessing_2024, 6_processed_esi); site table <store>/code/analytic_scripts/0_study_sites.csv.
# Outputs: <store>/9_revision2/tower_series/<sitename>_daily_pixel_series.csv
# Usage: Rscript scripts/analysis/step1.5_extract_tower_pixel_series.R <site_index> [test_start_date test_end_date]
# Dependencies: R packages terra, ncdf4

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

suppressPackageStartupMessages(library(terra))

# The site to extract is given on the command line.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript scripts/analysis/step1.5_extract_tower_pixel_series.R <site_index>")
}
site_index <- as.integer(args[1])

# Input root, output folder and the location of the tower.
base_dir <- "/scratch/dt1/yy4778/agri_drought"
out_dir  <- file.path(base_dir, "9_revision2", "tower_series")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

site_df  <- read.csv(file.path(base_dir, "code", "analytic_scripts", "0_study_sites.csv"))
sitename <- site_df$sitename[site_index]
site_lon <- site_df$lon[site_index]
site_lat <- site_df$lat[site_index]
site_xy  <- cbind(site_lon, site_lat)
cat("Site:", sitename, site_lon, site_lat, "\n")

# The extraction runs 14 days past the study period because VCI enters SMADI with a 14-day lag.
dates <- seq(as.Date("2016-01-01"), as.Date("2024-01-14"), by = "day")

# An optional second and third argument restrict the run to a short period for testing.
test_mode <- length(args) >= 3
if (test_mode) {
  dates <- seq(as.Date(args[2]), as.Date(args[3]), by = "day")
}

# Nested square windows (pixels of the 0.001 degree grid) that emulate coarser spatial supports.
window_sizes <- c(1, 5, 11, 21, 51)
half_max     <- (max(window_sizes) - 1) / 2

# Read a square block centred on the tower and return the mean of each nested window.
block_means <- function(file_path, layer = 1) {
  result <- rep(NA_real_, length(window_sizes))
  if (is.na(file_path) || !file.exists(file_path)) {
    return(result)
  }
  r <- try(rast(file_path), silent = TRUE)
  if (inherits(r, "try-error")) {
    return(result)
  }
  if (nlyr(r) > 1) {
    r <- r[[layer]]
  }
  row_c <- rowFromY(r, site_lat)
  col_c <- colFromX(r, site_lon)
  if (is.na(row_c) || is.na(col_c)) {
    return(result)
  }
  row_0 <- max(1, row_c - half_max)
  row_1 <- min(nrow(r), row_c + half_max)
  col_0 <- max(1, col_c - half_max)
  col_1 <- min(ncol(r), col_c + half_max)
  n_row <- row_1 - row_0 + 1
  n_col <- col_1 - col_0 + 1
  vals  <- try(values(r, row = row_0, nrows = n_row, col = col_0, ncols = n_col, mat = FALSE), silent = TRUE)
  if (inherits(vals, "try-error")) {
    return(result)
  }
  block <- matrix(vals, nrow = n_row, ncol = n_col, byrow = TRUE)
  row_i <- row_c - row_0 + 1
  col_i <- col_c - col_0 + 1
  for (w in seq_along(window_sizes)) {
    half_w <- (window_sizes[w] - 1) / 2
    rows   <- max(1, row_i - half_w):min(n_row, row_i + half_w)
    cols   <- max(1, col_i - half_w):min(n_col, col_i + half_w)
    sub    <- block[rows, cols]
    if (any(is.finite(sub))) {
      result[w] <- mean(sub[is.finite(sub)])
    }
  }
  result
}

# Value of a single pixel at the tower.
point_value <- function(file_path, layer = 1) {
  if (is.na(file_path) || !file.exists(file_path)) {
    return(NA_real_)
  }
  r <- try(rast(file_path), silent = TRUE)
  if (inherits(r, "try-error")) {
    return(NA_real_)
  }
  if (nlyr(r) > 1) {
    r <- r[[layer]]
  }
  v <- try(terra::extract(r, site_xy), silent = TRUE)
  if (inherits(v, "try-error")) {
    return(NA_real_)
  }
  as.numeric(v[1, 1])
}

# Mean of a square block of n x n native cells around the tower (used for 1 km S-GRAFS).
native_block_mean <- function(file_path, n_cells, layer = 1) {
  if (is.na(file_path) || !file.exists(file_path)) {
    return(NA_real_)
  }
  r <- try(rast(file_path), silent = TRUE)
  if (inherits(r, "try-error")) {
    return(NA_real_)
  }
  if (nlyr(r) > 1) {
    r <- r[[layer]]
  }
  row_c <- rowFromY(r, site_lat)
  col_c <- colFromX(r, site_lon)
  if (is.na(row_c) || is.na(col_c)) {
    return(NA_real_)
  }
  half_n <- (n_cells - 1) / 2
  row_0  <- max(1, row_c - half_n)
  col_0  <- max(1, col_c - half_n)
  n_row  <- min(nrow(r), row_c + half_n) - row_0 + 1
  n_col  <- min(ncol(r), col_c + half_n) - col_0 + 1
  vals   <- try(values(r, row = row_0, nrows = n_row, col = col_0, ncols = n_col, mat = FALSE), silent = TRUE)
  if (inherits(vals, "try-error") || !any(is.finite(vals))) {
    return(NA_real_)
  }
  mean(vals[is.finite(vals)])
}

# Map dates to files whose names carry an eight-digit date stamp.
date_file_map <- function(dir_path, pattern) {
  files <- list.files(dir_path, pattern = pattern, full.names = TRUE)
  if (length(files) == 0) {
    return(character(0))
  }
  stamps <- regmatches(basename(files), regexpr("[0-9]{8}", basename(files)))
  names(files) <- stamps
  files
}

# Continental and tile condition index folders, and the dated files of the fused, Landsat and
# ECOSTRESS inputs.
ci_aus   <- file.path(base_dir, "1_multi_ci_aus")
ci_local <- file.path(base_dir, "4_multi_ci_local", sitename)

lst_map     <- date_file_map(file.path(base_dir, "3_downscaled_lst", sitename), "ubESTARFM_LST_100m_")
ndvi_map    <- date_file_map(file.path(base_dir, "3_downscaled_ndvi_ubestarfm", sitename), "ubESTARFM_NDVI_NBAR_100m_")
landsat_dir <- file.path(base_dir, "legacy_landsat_preprocessing_2024")
ls_lst_map  <- date_file_map(file.path(landsat_dir, "1_landsat_lst_masked", sitename), "LST_SW_cloudrm_")
ls_ndvi_map <- date_file_map(file.path(landsat_dir, "1_landsat_ndvi_masked", sitename), "NDVI_NBAR_cloudrm_")
esi_map     <- date_file_map(file.path(base_dir, "6_processed_esi", sitename), "ECOSTRESS_ESI_daily_")

# Output columns, one matrix row per date.
win_names <- paste0("w", window_sizes)
col_names <- c(
  "date",
  "rsmci_smap_5km", "rtci_him_5km", "vci_mod_5km",
  "rsmci_smap_10km", "rtci_him_2km", "vci_mod_500m",
  "rsmci_smap_100m",
  paste0("rsmci_grafs_", win_names),
  paste0("rtci_fused_", win_names),
  paste0("vci_fused_", win_names),
  paste0("lst_fused_", win_names),
  paste0("ndvi_fused_", win_names),
  "sm_grafs_1km", "sm_grafs_5km",
  "lst_landsat", "ndvi_landsat",
  "esi_eco_w3", "esi_eco_w51"
)

out <- matrix(NA_real_, nrow = length(dates), ncol = length(col_names) - 1)
colnames(out) <- col_names[-1]

# Sample every source for one date at a time.
for (k in seq_along(dates)) {
  stamp <- format(dates[k], "%Y%m%d")

  out[k, "rsmci_smap_5km"]  <- point_value(file.path(ci_aus, "rsmci", "daily_5km", paste0(stamp, "_rSMCI_SMAP_daily_5km.tif")))
  out[k, "rtci_him_5km"]    <- point_value(file.path(ci_aus, "rtci", "daily_5km", paste0(stamp, "_rTCI_Himawari_daily_5km.tif")))
  out[k, "vci_mod_5km"]     <- point_value(file.path(ci_aus, "vci", "daily_5km", paste0(stamp, "_VCI_MODIS_daily_5km.tif")))
  out[k, "rsmci_smap_10km"] <- point_value(file.path(ci_aus, "rsmci", "daily", paste0(stamp, "_rSMCI_SMAP_daily_10km.tif")))
  out[k, "rtci_him_2km"]    <- point_value(file.path(ci_aus, "rtci", "daily", paste0(stamp, "_rTCI_Himawari_daily_2km.tif")))
  out[k, "vci_mod_500m"]    <- point_value(file.path(ci_aus, "vci", "daily", paste0(stamp, "_VCI_MODIS_daily_500m.tif")))

  out[k, "rsmci_smap_100m"] <- block_means(file.path(ci_local, "rsmci", "daily", paste0("rSMCI_SMAP_10km_", stamp, ".tif")))[1]
  out[k, paste0("rsmci_grafs_", win_names)] <- block_means(file.path(ci_local, "rsmci_grafs", "daily", paste0("rSMCI_S-GRAFS_1km_", stamp, ".tif")))
  out[k, paste0("rtci_fused_", win_names)]  <- block_means(file.path(ci_local, "rtci", "daily", paste0("rTCI_ubESTARFM_100m_", stamp, ".tif")))
  out[k, paste0("vci_fused_", win_names)]   <- block_means(file.path(ci_local, "vci_ub", "daily", paste0("VCI_ubESTARFM_100m_", stamp, ".tif")))

  lst_file  <- if (stamp %in% names(lst_map)) {
    lst_map[[stamp]]
  } else {
    NA
  }
  ndvi_file <- if (stamp %in% names(ndvi_map)) {
    ndvi_map[[stamp]]
  } else {
    NA
  }
  out[k, paste0("lst_fused_", win_names)]  <- block_means(lst_file)
  out[k, paste0("ndvi_fused_", win_names)] <- block_means(ndvi_file)

  grafs_file <- file.path(base_dir, "S-GRAFS", "SM_vol_1km", paste0("soil_moisture_vol_1km_", stamp, ".nc"))
  out[k, "sm_grafs_1km"] <- native_block_mean(grafs_file, 1)
  out[k, "sm_grafs_5km"] <- native_block_mean(grafs_file, 5)

  if (stamp %in% names(ls_lst_map)) {
    out[k, "lst_landsat"] <- block_means(ls_lst_map[[stamp]])[1]
  }
  if (stamp %in% names(ls_ndvi_map)) {
    out[k, "ndvi_landsat"] <- block_means(ls_ndvi_map[[stamp]])[1]
  }
  if (stamp %in% names(esi_map)) {
    esi_vals <- block_means(esi_map[[stamp]])
    out[k, "esi_eco_w3"]  <- point_value(esi_map[[stamp]])
    out[k, "esi_eco_w51"] <- esi_vals[length(esi_vals)]
  }

  if (k %% 200 == 0) {
    cat(format(Sys.time(), "%H:%M:%S"), sitename, stamp, "\n")
  }
}

out_df <- data.frame(date = format(dates, "%Y-%m-%d"), round(out, 4))
out_name <- if (test_mode) {
  "_daily_pixel_series_test.csv"
} else {
  "_daily_pixel_series.csv"
}
write.csv(out_df, file.path(out_dir, paste0(sitename, out_name)), row.names = FALSE)
cat("Done:", sitename, nrow(out_df), "days\n")
