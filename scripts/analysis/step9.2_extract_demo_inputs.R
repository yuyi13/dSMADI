#!/usr/bin/env Rscript
# Script: step9.2_extract_demo_inputs.R
# Objective: Cut the daily inputs of one week around Coleambally and the released weekly composite for the demo.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-22
# Last updated: 2026-12-22
# Inputs: The processing store named by DSMADI_DATA_ROOT (folder agri_drought/) and the weekly Australian files of the released dataset in the folder named by DSMADI_RELEASE_DIR.
# Outputs: ancillary/demo_coleambally/*.tif and demo/reference/dsmadi_weekly_100m_20190927.tif.
# Usage: DSMADI_DATA_ROOT=<store> DSMADI_RELEASE_DIR=<release>/DATA/AUSTRALIA/WEEKLY Rscript scripts/analysis/step9.2_extract_demo_inputs.R
# Dependencies: R packages terra, ncdf4

# Reference only: the processing store is not public. The step was run in
# December 2026, and its outputs are the inputs of demo/demo.R.

suppressPackageStartupMessages({
  library(terra)
  library(ncdf4)
})

script_file   <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file   <- gsub("~+~", " ", script_file, fixed = TRUE)
repo_root     <- normalizePath(file.path(dirname(script_file), "..", ".."))
input_dir     <- file.path(repo_root, "ancillary", "demo_coleambally")
reference_dir <- file.path(repo_root, "demo", "reference")

store       <- file.path(Sys.getenv("DSMADI_DATA_ROOT"), "agri_drought")
release_dir <- Sys.getenv("DSMADI_RELEASE_DIR")
if (!dir.exists(store) || !dir.exists(release_dir)) {
  stop("Set DSMADI_DATA_ROOT and DSMADI_RELEASE_DIR to existing folders.")
}

# The week is the second column of Fig. 10, and the window is its zoomed view.
# The index uses the vegetation of 14 days later, so the NDVI days fall in
# October 2019.
WEEK_DAYS <- seq(as.Date("2019-09-27"), by = "day", length.out = 7)
NDVI_DAYS <- WEEK_DAYS + 14
WINDOW    <- ext(146.05, 146.15, -34.75, -34.65)

# Write layers unchanged as compressed 32-bit floating point numbers, so that
# the demo starts from the same values as the pipeline.
write_float_tif <- function(layers, layer_names, file_path) {
  names(layers) <- layer_names
  writeRaster(
    layers,
    filename  = file_path,
    datatype  = "FLT4S",
    gdal      = c("COMPRESS=DEFLATE", "PREDICTOR=3", "ZLEVEL=9", "INTERLEAVE=BAND"),
    overwrite = TRUE
  )
  message("Wrote ", basename(file_path), " (", format(file.size(file_path) / 1e6, digits = 2), " MB)")
}

# Bounds of the calendar months from step 4.1 of the Australian pipeline, the
# lower and the upper one for each month.
read_bounds <- function(folder, prefix, months) {
  bound_files <- as.vector(t(outer(months, c("min_0.025", "max_0.975"), function(month, bound) {
    file.path(store, "1_cond_index_cap", "ci", folder, paste0(prefix, "_2016-2023_", month, "_", bound, ".tif"))
  })))
  rast(bound_files)
}
bound_names <- function(months) {
  as.vector(t(outer(months, c("lower", "upper"), paste, sep = "_")))
}

dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(reference_dir, recursive = TRUE, showWarnings = FALSE)

# Soil moisture keeps its 1 km grid, with a margin of three cells for the
# bilinear resampling.
sm_window <- extend(WINDOW, 0.03)
sm_daily  <- rast(lapply(WEEK_DAYS, function(day) {
  rast(file.path(store, "S-GRAFS", "SM_vol_1km", format(day, "soil_moisture_vol_1km_%Y%m%d.nc")))[["soil_moisture"]]
}))
write_float_tif(
  crop(sm_daily, sm_window, snap = "out"),
  format(WEEK_DAYS),
  file.path(input_dir, "sm_sgrafs_1km_daily.tif")
)
write_float_tif(
  crop(read_bounds(file.path("aus", "grafs"), "grafs", c("09", "10")), sm_window, snap = "out"),
  bound_names(c("09", "10")),
  file.path(input_dir, "sm_sgrafs_1km_bounds.tif")
)

# Fused LST of the week.
lst_daily <- rast(vapply(WEEK_DAYS, function(day) {
  list.files(
    file.path(store, "3_downscaled_lst", "Yanco"),
    pattern    = paste0("ubESTARFM_LST_100m_", format(as.Date(day, origin = "1970-01-01"), "%Y%m%d")),
    full.names = TRUE
  )
}, character(1)))
write_float_tif(crop(lst_daily, WINDOW), format(WEEK_DAYS), file.path(input_dir, "lst_fused_100m_daily.tif"))
write_float_tif(
  crop(read_bounds(file.path("local", "Yanco", "lst"), "lst", c("09", "10")), WINDOW),
  bound_names(c("09", "10")),
  file.path(input_dir, "lst_fused_100m_bounds.tif")
)

# Fused NDVI of 14 days later.
ndvi_daily <- rast(file.path(store, "3_downscaled_ndvi_ubestarfm", "Yanco", format(NDVI_DAYS, "ubESTARFM_NDVI_NBAR_100m_%Y%m%d.tif")))
write_float_tif(crop(ndvi_daily, WINDOW), format(NDVI_DAYS), file.path(input_dir, "ndvi_fused_100m_daily.tif"))
write_float_tif(
  crop(read_bounds(file.path("local", "Yanco", "ndvi_ub"), "ndvi_ub", "10"), WINDOW),
  bound_names("10"),
  file.path(input_dir, "ndvi_fused_100m_bounds.tif")
)

# The reference is the same week and window of the released dataset. The file
# is opened with ncdf4, because only one of its 418 weeks is needed.
release_file <- nc_open(file.path(release_dir, "dSMADI_AU_YNC_100m_weekly_2016-2023.nc"))
week_starts  <- as.Date("2016-01-01") + 7 * (seq_len(release_file$dim$time$len) - 1)
composite    <- ncvar_get(release_file, "dSMADI", start = c(1, 1, which(week_starts == WEEK_DAYS[1])), count = c(-1, -1, 1))
nc_close(release_file)

reference <- rast(ext(146, 147, -35.3, -34.3), resolution = 0.001, crs = "EPSG:4326")
values(reference) <- as.vector(composite)
write_float_tif(crop(reference, WINDOW), format(WEEK_DAYS[1]), file.path(reference_dir, "dsmadi_weekly_100m_20190927.tif"))
