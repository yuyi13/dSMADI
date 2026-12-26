#!/usr/bin/env Rscript
# Script: fig05_smadi_spei_correlation_maps.R
# Objective: Reproduce Fig. 5: maps of the absolute Pearson correlation of monthly SMADI and rSMCI with the SPEI at five time scales, and of their difference.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-03-18
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/fig05_absolute_correlations.tif, fig05_correlation_differences.tif, fig05_correlation_medians.csv; outlines in ancillary/
# Outputs: scripts/figures/outputs/fig05_smadi_spei_correlation_maps.png
# Usage: Rscript scripts/figures/fig05_smadi_spei_correlation_maps.R
# Dependencies: R packages terra, viridisLite
# Plotting adapted from the original analysis code: fig_5_cor_aus.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "australia_map_utils.R"))

# The medians printed as "WSZ" are those of the bounding box of the zone, as
# in the published figure (see scripts/figures/source_data/README.md).
save_correlation_maps(
  "fig05_smadi_spei_correlation_maps.png",
  figure_name = "fig05",
  row_labels  = expression(R[abs] ~ "(SMADI)", R[abs] ~ "(rSMCI)", R[diff]),
  row_label_y = c(197, 601, 1015)
)
