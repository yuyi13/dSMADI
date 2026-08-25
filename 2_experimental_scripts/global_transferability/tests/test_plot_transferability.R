#!/usr/bin/env Rscript
# Script: test_plot_transferability.R
# Objective: Verify event-month selection and metric labels used by transferability plots.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-07-28
# Last updated: 2026-08-25
# Inputs: Pure functions from 10_plot_transferability.R and synthetic weekly data.
# Outputs: Stopifnot-based R test status.
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/tests/test_plot_transferability.R
# Dependencies: Base R

source("/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/10_plot_transferability.R")

weekly <- data.frame(
  week = as.Date(c("2020-01-06", "2020-02-03", "2020-03-02")),
  site_id = "US-Mo3",
  tower_smadi = c(0.2, NA, 0.8),
  moderate_smadi = c(0.1, 0.4, 0.7),
  highres_smadi = c(0.3, 0.5, 0.9)
)
months <- select_event_months(weekly, "US-Mo3", count = 2)
stopifnot(identical(months, c("2020-03", "2020-01")))

metrics <- data.frame(
  site_id = "US-Mo3",
  comparison = "footprint_vs_5km",
  n = 10,
  correlation = 0.75
)
label <- format_metric(metrics, "US-Mo3", "footprint_vs_5km")
stopifnot(identical(label, "Footprint vs 5 km: R = 0.75 (N = 10)"))

cat("test_plot_transferability.R passed\n")
