#!/usr/bin/env Rscript
# Script: test_plot_evaluation.R
# Objective: Check the choice of the mapped months and the labels of the figures.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-07-28
# Last updated: 2026-12-25
# Inputs: Functions of step6.2_plot_evaluation.R and synthetic weekly values.
# Outputs: The line "test_plot_evaluation.R passed", or an error.
# Usage: Rscript pipeline/global/tests/test_plot_evaluation.R
# Dependencies: Base R

# Folder of the workflow. R writes a space in the path of the script as ~+~.
test_file     <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
test_file     <- gsub("~+~", " ", test_file, fixed = TRUE)
workflow_root <- dirname(dirname(normalizePath(test_file)))
source(file.path(workflow_root, "step6.2_plot_evaluation.R"))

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

cat("test_plot_evaluation.R passed\n")
