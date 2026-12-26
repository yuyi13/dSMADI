#!/usr/bin/env Rscript
# Script: test_smadi.R
# Objective: Check the index formulas, the monthly bounds, the 14-day lag, the grid check, and the default fusion variant.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-06-20
# Last updated: 2026-12-25
# Inputs: Functions of step5.1_calculate_smadi.R, workflow_config.yaml, and synthetic values.
# Outputs: The line "test_smadi.R passed", or an error.
# Usage: Rscript pipeline/global/tests/test_smadi.R
# Dependencies: R package terra

# Folder of the workflow. R writes a space in the path of the script as ~+~.
test_file     <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
test_file     <- gsub("~+~", " ", test_file, fixed = TRUE)
workflow_root <- dirname(dirname(normalizePath(test_file)))
source(file.path(workflow_root, "step5.1_calculate_smadi.R"))

stopifnot(identical(
  smadi_processing_version("modis"),
  "smadi_global_modis_lst_ndvi_sg31_sg3m_v6"
))
stopifnot(identical(
  smadi_processing_version("viirs"),
  "smadi_global_vnp43ia4_all_processed_lst_sg31_sg3m_v5"
))

config_lines <- readLines(
  file.path(workflow_root, "workflow_config.yaml"),
  warn = FALSE
)
stopifnot(any(
  trimws(config_lines) == "highres_fusion_variant: gapfilled"
))

stopifnot(isTRUE(all.equal(
  calculate_rsmci(c(0.2, 0.5, 0.8), 0.1, 0.9),
  c(0.875, 0.5, 0.125)
)))
stopifnot(isTRUE(all.equal(
  calculate_rtci(c(280, 290, 300), 275, 305),
  c(1 / 6, 0.5, 5 / 6)
)))
stopifnot(isTRUE(all.equal(
  calculate_vci(c(0.2, 0.5, 0.8), 0.1, 0.9),
  c(0.125, 0.5, 0.875)
)))
raw <- calculate_smadi_raw(0.5, 0.6, 0.3)
stopifnot(isTRUE(all.equal(raw, 1.0)))
stopifnot(isTRUE(all.equal(
  calculate_smadi_log(raw),
  log(2, base = 40)
)))
stopifnot(is.na(calculate_rsmci(0.4, 1, 1)))
stopifnot(is.na(calculate_smadi_raw(0.5, 0.6, 0)))

dates <- as.Date(c("2019-01-01", "2019-01-15"))
lagged <- lag_vci_forward(dates, c(0.2, 0.8), lag_days = 14)
stopifnot(isTRUE(all.equal(lagged, c(0.8, NA_real_))))

if (requireNamespace("terra", quietly = TRUE)) {
  raster <- terra::rast(
    nrows = 2,
    ncols = 2,
    xmin = 0,
    xmax = 1,
    ymin = 0,
    ymax = 1,
    crs = "EPSG:4326",
    vals = c(-1, 0.5, 2, NA)
  )
  test_site <- data.frame(
    site_id = "test",
    min_lon = 0,
    max_lon = 1,
    min_lat = 0,
    max_lat = 1
  )
  stopifnot(isTRUE(validate_raster_grid(raster, test_site, 0.5)))
  clamped <- clamp_ci(raster)
  stopifnot(inherits(clamped, "SpatRaster"))
  stopifnot(isTRUE(all.equal(
    as.vector(terra::values(clamped)),
    c(0.025, 0.5, 0.975, NA_real_)
  )))
  raster_path <- tempfile(fileext = ".tif")
  terra::writeRaster(raster, raster_path)
  raster_map <- stats::setNames(raster_path, "2020-01-01")
  extracted <- extract_raster_series(
    raster_map,
    as.Date("2020-01-01"),
    longitude = 0.25,
    latitude = 0.25
  )
  stopifnot(isTRUE(all.equal(extracted, 2)))
  unlink(raster_path)

  climatology_root <- tempfile("smadi_climatology_")
  dir.create(climatology_root)
  source_paths <- character(24)
  path_index   <- 1
  for (month in seq_len(12)) {
    for (day in seq_len(2)) {
      signal <- terra::rast(
        nrows = 1,
        ncols = 1,
        xmin = 0,
        xmax = 1,
        ymin = 0,
        ymax = 1,
        crs = "EPSG:4326",
        vals = month + day - 1
      )
      auxiliary <- signal
      terra::values(auxiliary) <- 65000 + month
      multiband <- c(signal, auxiliary)
      names(multiband) <- c("signal", "auxiliary")
      path <- file.path(
        climatology_root,
        sprintf("source_2020%02d%02d_0p05.tif", month, day)
      )
      terra::writeRaster(multiband, path)
      source_paths[[path_index]] <- path
      path_index <- path_index + 1
    }
  }
  climatologies <- monthly_quantile_rasters(
    files = source_paths,
    output_root = file.path(climatology_root, "output"),
    variable = "test",
    lower_probability = 0,
    upper_probability = 1,
    overwrite = TRUE,
    band = "signal"
  )
  january_low <- terra::values(
    terra::rast(climatologies[[1]]$lower)
  )[[1]]
  january_high <- terra::values(
    terra::rast(climatologies[[1]]$upper)
  )[[1]]
  stopifnot(january_low == 1, january_high == 2)
  unlink(climatology_root, recursive = TRUE)

  source_root <- tempfile("smadi_sources_")
  tower_directory <- file.path(
    source_root,
    "fused_gapfilled",
    "ndvi",
    "modis",
    "US-Mo3",
    "2020"
  )
  dir.create(tower_directory, recursive = TRUE)
  tower_path <- file.path(
    tower_directory,
    "fused_ndvi_modis_US-Mo3_20200101_0p001.tif"
  )
  file.create(tower_path)
  source_config <- list(paths = list(scratch_root = source_root))
  stopifnot(identical(
    tower_ndvi_files(source_config, "US-Mo3", "modis"),
    tower_path
  ))
  unlink(source_root, recursive = TRUE)
}

cat("test_smadi.R passed\n")
