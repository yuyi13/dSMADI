#!/usr/bin/env Rscript
# Script: test_compare_modis_viirs_ndvi.R
# Objective: Check the metric, outlier, inventory and extraction functions of the MODIS and VIIRS comparison (step 6.2) with small synthetic values.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-20
# Last updated: 2026-12-22
# Inputs: scripts/analysis/step6.2_compare_modis_viirs_ndvi.R
# Outputs: R exit status and a success message; temporary files only.
# Usage: Rscript scripts/analysis/tests/test_compare_modis_viirs_ndvi.R
# Dependencies: R package terra

# The paths are taken relative to this file, so the test can be started from any folder.
# R writes a space in the path of the script as ~+~.
file_arg <- grep("--file=", commandArgs(FALSE), value = TRUE)[1]
test_dir <- dirname(normalizePath(gsub("~+~", " ", sub("--file=", "", file_arg), fixed = TRUE)))

# Loading the script defines its functions; it runs only when it is called directly.
env <- new.env(parent = globalenv())
sys.source(file.path(test_dir, "..", "step6.2_compare_modis_viirs_ndvi.R"), envir = env)

# Metrics of three paired values.
paired_values <- data.frame(modis_ndvi = c(0.2, 0.4, 0.6), viirs_ndvi = c(0.3, 0.3, 0.7))
paired_values$delta_ndvi <- paired_values$modis_ndvi - paired_values$viirs_ndvi
metrics <- env$calculate_metrics(paired_values)
stopifnot(
  metrics$n == 3,
  all.equal(metrics$bias, mean(c(-0.1, 0.1, -0.1))),
  all.equal(metrics$median_bias, -0.1),
  all.equal(metrics$ubrmse, sd(c(-0.1, 0.1, -0.1))),
  all.equal(metrics$rmse, sqrt(mean(c(-0.1, 0.1, -0.1)^2))),
  all.equal(metrics$correlation, cor(paired_values$modis_ndvi, paired_values$viirs_ndvi))
)

# Missing pairs give a count of zero and missing metrics.
empty_metrics <- env$calculate_metrics(
  data.frame(modis_ndvi = NA_real_, viirs_ndvi = NA_real_, delta_ndvi = NA_real_)
)
stopifnot(empty_metrics$n == 0L, is.na(empty_metrics$bias))

# Every group receives its own metrics.
grouped_values <- rbind(
  transform(paired_values, sitename = "SiteA", siteid = "AAA"),
  transform(paired_values, sitename = "SiteB", siteid = "BBB")
)
grouped_metrics <- env$summarise_groups(grouped_values, c("sitename", "siteid"))
stopifnot(nrow(grouped_metrics) == 2L, all(grouped_metrics$n == 3L))

# One large difference is flagged as an outlier and the small ones are kept.
differences <- c(seq(-0.020, 0.015, by = 0.005), 0.450)
daily_values <- data.frame(
  date       = as.Date("2020-01-01") + seq_along(differences),
  siteid     = "SYN",
  modis_ndvi = 0.5 + differences,
  viirs_ndvi = 0.5,
  delta_ndvi = differences
)
flagged_values <- env$flag_scatter_outliers(daily_values)
stopifnot(
  sum(flagged_values$scatter_outlier) == 1L,
  flagged_values$scatter_outlier[which.max(flagged_values$delta_ndvi)]
)

# A complete inventory passes and a failed download stops the check.
temporary_dir <- tempfile("modis_viirs_test_")
dir.create(temporary_dir)
downloaded_file <- file.path(temporary_dir, "downloaded.tif")
invisible(file.create(downloaded_file))
inventory <- data.frame(
  date   = c("2023-01-01", "2023-01-02"),
  siteid = "YNC",
  path   = downloaded_file,
  status = c("downloaded", "skipped_valid")
)
stopifnot(env$validate_inventory(inventory, expected_rows = 2L))
inventory$status[2] <- "failed"
failure_detected <- tryCatch({
  env$validate_inventory(inventory, expected_rows = 2L)
  FALSE
}, error = function(error) {
  TRUE
})
stopifnot(failure_detected)

# Extraction at a tower from two days of synthetic maps. The value outside -1 to 1 becomes missing and
# the third day, which has no VIIRS file, is left out.
env$MODIS_ROOT <- file.path(temporary_dir, "modis")
env$VIIRS_ROOT <- file.path(temporary_dir, "viirs")
for (folder in c(env$MODIS_ROOT, env$VIIRS_ROOT)) {
  dir.create(file.path(folder, "Synthetic"), recursive = TRUE)
}
write_map <- function(value, folder, file_name) {
  map <- terra::rast(nrows = 4, ncols = 4, xmin = 146, xmax = 147, ymin = -35, ymax = -34, crs = "EPSG:4326", vals = value)
  terra::writeRaster(map, file.path(folder, "Synthetic", file_name))
}
write_map(0.5, env$MODIS_ROOT, "MCD43A4_NDVI_NBAR_20230101.tif")
write_map(0.4, env$VIIRS_ROOT, "VNP43IA4_NDVI_NBAR_20230101.tif")
write_map(9.9, env$MODIS_ROOT, "MCD43A4_NDVI_NBAR_20230102.tif")
write_map(0.4, env$VIIRS_ROOT, "VNP43IA4_NDVI_NBAR_20230102.tif")
write_map(0.5, env$MODIS_ROOT, "MCD43A4_NDVI_NBAR_20230103.tif")
tower <- data.frame(sitename = "Synthetic", siteid = "SYN", lon = 146.3, lat = -34.6)
extracted <- env$extract_site_year(tower, 2023)
stopifnot(
  identical(format(extracted$date), c("2023-01-01", "2023-01-02")),
  all.equal(extracted$delta_ndvi[1], 0.1, tolerance = 1e-6),
  is.na(extracted$modis_ndvi[2]),
  is.na(extracted$delta_ndvi[2])
)

unlink(temporary_dir, recursive = TRUE)
message("MODIS and VIIRS comparison: all checks passed")
