#!/usr/bin/env Rscript
# Script: demo.R
# Objective: Show dSMADI in two steps: calculate the index of one week from its daily inputs, and plot the time series of monthly maps that is saved in this repository.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-22
# Last updated: 2026-12-26
# Inputs: ancillary/demo_coleambally/*.tif and demo/reference/dsmadi_weekly_100m_20190927.tif (step 1), scripts/figures/source_data/fig07_dsmadi_100m.tif (step 2).
# Outputs: demo/outputs/ with dsmadi_weekly_100m_20190927.tif and fig_demo_step1_weekly_dsmadi.png (step 1), and fig_demo_step2_monthly_dsmadi.png (step 2).
# Usage: Rscript demo/demo.R
# Dependencies: R package terra

# Stop early with one clear message when the package is missing. The demo does
# not install anything itself, so it never changes the user's R library.
if (!requireNamespace("terra", quietly = TRUE)) {
  stop("Missing R package: terra\nInstall it with: install.packages(\"terra\")")
}

suppressPackageStartupMessages(library(terra))

# Locate the repository root from the path of this script, so that the demo
# runs from any working directory.
script_args <- commandArgs(trailingOnly = FALSE)
script_file <- sub("^--file=", "", grep("^--file=", script_args, value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
repo_root   <- normalizePath(file.path(dirname(script_file), ".."), mustWork = TRUE)

input_dir       <- file.path(repo_root, "ancillary", "demo_coleambally")
reference_dir   <- file.path(repo_root, "demo", "reference")
source_data_dir <- file.path(repo_root, "scripts", "figures", "source_data")
output_dir      <- file.path(repo_root, "demo", "outputs")
composite_name  <- "dsmadi_weekly_100m_20190927.tif"

# The two steps below hold the calculation and the data. The functions that
# draw the figures are in plot_utils.R.
source(file.path(repo_root, "demo", "plot_utils.R"))

# Generated files go to demo/outputs/, which Git ignores, so a run never
# changes a tracked file.
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ----------------------------------------------------------------------------
# Step 1: calculate the dSMADI of one week, 27 September to 3 October 2019
# ----------------------------------------------------------------------------

message("Step 1: calculate the dSMADI of one week from its daily inputs")

# Daily inputs of the week: near-surface soil moisture (SM) at 1 km, and land
# surface temperature (LST) and NDVI at 100 m from the spatiotemporal fusion.
sm_daily   <- rast(file.path(input_dir, "sm_sgrafs_1km_daily.tif"))
lst_daily  <- rast(file.path(input_dir, "lst_fused_100m_daily.tif"))
ndvi_daily <- rast(file.path(input_dir, "ndvi_fused_100m_daily.tif"))

# Bounds of each input in each calendar month: the 2.5th and the 97.5th
# percentile of 2016-2023. They remove the seasonal cycle from the index.
sm_bounds   <- rast(file.path(input_dir, "sm_sgrafs_1km_bounds.tif"))
lst_bounds  <- rast(file.path(input_dir, "lst_fused_100m_bounds.tif"))
ndvi_bounds <- rast(file.path(input_dir, "ndvi_fused_100m_bounds.tif"))

# The 100 m grid of the index.
target_grid <- rast(lst_daily, nlyrs = 1)

# Place a value between the bounds of its month, on a scale from 0 to 1, and
# limit it to 0.025-0.975. With reversed = TRUE the scale runs from the upper
# to the lower bound.
condition_index <- function(value, bounds, month, reversed = FALSE) {
  lower <- bounds[[paste0(month, "_lower")]]
  upper <- bounds[[paste0(month, "_upper")]]

  if (reversed) {
    index <- (upper - value) / (upper - lower)
  } else {
    index <- (value - lower) / (upper - lower)
  }
  clamp(index, lower = 0.025, upper = 0.975)
}

# Resample soil moisture and its bounds to the 100 m grid.
to_target_grid <- function(layer) {
  project(layer, target_grid, method = "bilinear")
}

week_days   <- as.Date(names(lst_daily))
dsmadi_days <- vector("list", length(week_days))

for (day_index in seq_along(week_days)) {
  # Vegetation responds to drought with a delay, so each day is combined with
  # the NDVI of 14 days later and the bounds of that month.
  month      <- format(week_days[day_index], "%m")
  ndvi_month <- format(as.Date(names(ndvi_daily)[day_index]), "%m")

  # Dry soil gives a high reversed soil moisture condition index (rSMCI), and
  # a hot surface a high reversed temperature condition index (rTCI). Dense
  # vegetation gives a high vegetation condition index (VCI).
  rsmci <- condition_index(to_target_grid(sm_daily[[day_index]]), to_target_grid(sm_bounds), month, reversed = TRUE)
  rtci  <- condition_index(lst_daily[[day_index]], lst_bounds, month)
  vci   <- condition_index(ndvi_daily[[day_index]], ndvi_bounds, ndvi_month)

  # The index is high when the soil is dry, the surface is hot and the
  # vegetation is sparse for the time of the year. The logarithm with base 40
  # puts the skewed ratio on a scale from 0 to 1.
  dsmadi_days[[day_index]] <- log(rsmci * rtci / vci + 1) / log(40)
}

# The weekly composite is the median of the valid days.
dsmadi_weekly        <- median(rast(dsmadi_days), na.rm = TRUE)
names(dsmadi_weekly) <- format(week_days[1])
writeRaster(dsmadi_weekly, file.path(output_dir, composite_name), overwrite = TRUE)

# The released dataset holds the same week. Stop when the calculation differs.
released     <- rast(file.path(reference_dir, composite_name))
largest_diff <- global(abs(dsmadi_weekly - released), "max", na.rm = TRUE)[[1]]
same_gaps    <- all(is.na(values(dsmadi_weekly)) == is.na(values(released)))

if (!same_gaps || largest_diff > 1e-5) {
  stop("The weekly dSMADI differs from the released dataset by up to ", signif(largest_diff, 2), ".")
}
weekly_median <- global(dsmadi_weekly, median, na.rm = TRUE)[[1]]
message("  Week from ", week_days[1], ": median dSMADI ", round(weekly_median, 2), " over 10 x 10 km")
message("  It agrees with the released dataset (largest difference ", signif(largest_diff, 2), ")")

# The dashed square in the map marks the Coleambally Irrigation Area (CIA) of
# the paper, 4 x 4 km, which step 2 shows.
cia_window <- ext(146.07, 146.11, -34.74, -34.70)
plot_weekly_map(dsmadi_weekly, week_days, cia_window, file.path(output_dir, "fig_demo_step1_weekly_dsmadi.png"))

# ----------------------------------------------------------------------------
# Step 2: plot the dSMADI time series saved in this repository
# ----------------------------------------------------------------------------

message("Step 2: plot the monthly dSMADI saved in this repository")

# Twelve monthly composites of the released dataset for the CIA, July 2019 to
# June 2020. They are also the row of dSMADI in Fig. 7. This step reads and
# plots them; it calculates no index.
dsmadi_monthly  <- rast(file.path(source_data_dir, "fig07_dsmadi_100m.tif"))
monthly_medians <- global(dsmadi_monthly, median, na.rm = TRUE)[[1]]

message("  Median dSMADI of each month over 4 x 4 km:")
print(setNames(round(monthly_medians, 2), names(dsmadi_monthly)))

plot_monthly_series(
  dsmadi_monthly,
  title = "dSMADI: A high spatiotemporal resolution drought index",
  path  = file.path(output_dir, "fig_demo_step2_monthly_dsmadi.png")
)

message("Outputs: ", output_dir)
