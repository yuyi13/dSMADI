#!/usr/bin/env Rscript
# Script: test_evaluation.R
# Objective: Check the correlations, weekly medians, shared samples, raster extraction, and Priestley-Taylor equations.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-06-20
# Last updated: 2026-12-25
# Inputs: Functions of step6.1_evaluate_at_towers.R and synthetic values.
# Outputs: The line "test_evaluation.R passed", or an error.
# Usage: Rscript pipeline/global/tests/test_evaluation.R
# Dependencies: R package terra

# Folder of the workflow. R writes a space in the path of the script as ~+~.
test_file     <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
test_file     <- gsub("~+~", " ", test_file, fixed = TRUE)
workflow_root <- dirname(dirname(normalizePath(test_file)))
source(file.path(workflow_root, "step6.1_evaluate_at_towers.R"))

metrics <- calculate_metrics(c(1, 2, 3), c(1, 3, 2))
stopifnot(metrics$n == 3)
stopifnot(isTRUE(all.equal(metrics$correlation, 0.5)))
stopifnot(identical(names(metrics), c("n", "correlation")))

daily <- data.frame(
  date = as.Date(c("2020-01-06", "2020-01-07", "2020-01-13")),
  tower_smadi = c(0.2, 0.4, 0.8),
  moderate_smadi = c(0.3, 0.5, 0.7),
  highres_smadi = c(0.1, 0.6, 0.9)
)
weekly <- weekly_median(
  daily,
  "date",
  c("tower_smadi", "moderate_smadi", "highres_smadi")
)
stopifnot(nrow(weekly) == 2)
stopifnot(isTRUE(all.equal(weekly$tower_smadi[[1]], 0.3)))
keep <- shared_complete_cases(
  data.frame(
    tower_smadi = c(0.1, 0.2, NA),
    moderate_smadi = c(0.2, NA, 0.3),
    highres_smadi = c(0.3, 0.4, 0.5)
  )
)
stopifnot(identical(keep, c(TRUE, FALSE, FALSE)))

comparison_rows <- smadi_correlation_rows(
  data.frame(
    tower_smadi = c(1, 2, 3),
    moderate_smadi = c(1, 3, 2),
    highres_smadi = c(3, 2, 1)
  )
)
stopifnot(identical(
  comparison_rows$comparison,
  c("footprint_vs_5km", "footprint_vs_100m", "5km_vs_100m")
))
stopifnot(all(comparison_rows$n == 3))

pet <- priestley_taylor_pet(
  netrad = 500,
  ground_heat = 50,
  air_temperature_c = 25,
  pressure_kpa = 100
)
stopifnot(is.finite(pet), pet > 0)
stopifnot(isTRUE(all.equal(esi_like_pt(200, pet), 200 / pet)))
stopifnot(is.na(priestley_taylor_pet(-10, 0, 25, 100)))

if (requireNamespace("terra", quietly = TRUE)) {
  raster <- terra::rast(
    nrows = 2,
    ncols = 2,
    xmin = 0,
    xmax = 1,
    ymin = 0,
    ymax = 1,
    crs = "EPSG:4326",
    vals = 1:4
  )
  raster_path <- tempfile(fileext = ".tif")
  terra::writeRaster(raster, raster_path)
  raster_map <- stats::setNames(raster_path, "2020-01-01")
  extracted <- extract_raster_values(
    raster_map,
    as.Date("2020-01-01"),
    longitude = 0.25,
    latitude = 0.25
  )
  stopifnot(isTRUE(all.equal(extracted, 3)))
  unlink(raster_path)
}

cat("test_evaluation.R passed\n")
