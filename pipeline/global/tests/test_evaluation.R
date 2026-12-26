#!/usr/bin/env Rscript
# Script: test_evaluation.R
# Objective: Verify evaluation metrics, raster extraction, weekly medians, shared samples, and Priestley-Taylor calculations.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-06-20
# Last updated: 2026-08-25
# Inputs: Pure functions from 09_evaluate_transferability.R.
# Outputs: Stopifnot-based R test status.
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/tests/test_evaluation.R
# Dependencies: Base R

source("/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/09_evaluate_transferability.R")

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
