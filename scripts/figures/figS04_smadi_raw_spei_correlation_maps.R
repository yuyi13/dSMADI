#!/usr/bin/env Rscript
# Script: figS04_smadi_raw_spei_correlation_maps.R
# Objective: Reproduce Fig. S4: the correlation maps of Fig. 5 for SMADI before the logarithmic transformation.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-08-17
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figS04_absolute_correlations.tif, figS04_correlation_differences.tif, figS04_correlation_medians.csv; outlines in ancillary/
# Outputs: scripts/figures/outputs/figS04_smadi_raw_spei_correlation_maps.png
# Usage: Rscript scripts/figures/figS04_smadi_raw_spei_correlation_maps.R
# Dependencies: R packages terra, viridisLite
# Plotting adapted from the original analysis code: fig_5_cor_aus_unscaled.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "australia_map_utils.R"))

# The medians printed as "WSZ" are those of the bounding box of the zone, as
# in the published figure (see scripts/figures/source_data/README.md).
save_correlation_maps(
  "figS04_smadi_raw_spei_correlation_maps.png",
  figure_name = "figS04",
  row_labels  = expression(R[abs] ~ "(SMADI"[raw] * ")", R[abs] ~ "(rSMCI)", R[diff]),
  row_label_y = c(172, 600, 1014)
)
