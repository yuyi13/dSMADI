#!/usr/bin/env Rscript
# Script: figS09_signed_spatial_correlation.R
# Objective: Reproduce Fig. S9 of the dSMADI paper: signed spatial Spearman correlations (R) between ECOSTRESS ESI and dSMADI or its components in the 31 scenes of Fig. 11 over the YNC tile, by cropland class, for (a) the full 100 m fields and (b) the sub-kilometre anomalies.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figS09_spatial_correlations_by_component.csv
# Outputs: scripts/figures/outputs/figS09_signed_spatial_correlation.png
# Usage: Rscript scripts/figures/figS09_signed_spatial_correlation.R
# Dependencies: base R
# Plotting adapted from the original analysis code: 21_supp_figures.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "raincloud_utils.R"))

# dSMADI and its components, in plotting order.
VARIABLES       <- c("dsmadi", "rsmci", "rtci", "vcilag")
VARIABLE_LABELS <- expression("dSMADI", "rSMCI", "rTCI", "VCI"[lag])

# Cropland classes with the colours of Fig. 11, and the horizontal shift of
# their clouds around the position of a variable.
CLASSES       <- c("irrigated", "rainfed", "non_crop")
CLASS_LABELS  <- c("Irrigated cropland", "Rainfed cropland", "Non-crop")
CLASS_COLOURS <- NEJM_COLOURS[c("blue", "red", "yellow")]
CLASS_SHIFT   <- c(-0.3, 0, 0.3)

# One panel: three rain clouds, one per class, for each of the four variables.
draw_panel <- function(correlations, column, title) {
  plot(
    NA,
    xlim = c(0.45, length(VARIABLES) + 0.55),
    ylim = c(-0.8, 0.8),
    xaxt = "n",
    yaxt = "n",
    xlab = "",
    ylab = "Spatial R with ECOSTRESS ESI",
    xaxs = "i"
  )
  minus_axis(2, seq(-0.8, 0.8, 0.4))
  abline(h = 0, col = "grey40")
  abline(v = seq_along(VARIABLES)[-1] - 0.5, col = "grey90")

  for (variable_index in seq_along(VARIABLES)) {
    for (class_index in seq_along(CLASSES)) {
      in_cloud <- correlations$variable == VARIABLES[variable_index] & correlations$class_label == CLASSES[class_index]
      raincloud(
        correlations[[column]][in_cloud], variable_index + CLASS_SHIFT[class_index], CLASS_COLOURS[class_index],
        cloud_width  = 0.13,
        offset       = 0.055,
        box_width    = 0.028,
        jitter_width = 0.022,
        point_cex    = 0.75
      )
    }
  }

  usr <- par("usr")
  text(seq_along(VARIABLES), usr[3] - 0.05 * diff(usr[3:4]), VARIABLE_LABELS, xpd = NA, adj = c(0.5, 1), cex = 1)
  panel_title(title)
}

correlation_df <- read.csv(source_data_path("figS09_spatial_correlations_by_component.csv"), stringsAsFactors = FALSE)

draw_figure <- function() {
  set_base_style()
  par(mfrow = c(2, 1), cex = 1, mar = c(2.3, 4.6, 1.9, 0.5), oma = c(1.9, 0, 0, 0), mgp = c(3.0, 0.7, 0))
  set.seed(JITTER_SEED)

  draw_panel(correlation_df, "rho_full", "(a) Full fields (100 m pixels)")
  draw_panel(correlation_df, "rho_subkm", "(b) Sub-kilometre anomalies (1 km block means removed)")
  bottom_key(CLASS_LABELS, with_alpha(CLASS_COLOURS), y = 0.022, cex = 0.95, gap = 0.04)
}

save_png("figS09_signed_spatial_correlation.png", width = 2600, height = 2150, res = 290, draw = draw_figure)

# Values beyond the whiskers over all 24 clouds, whose number the caption states.
cloud_id    <- paste(correlation_df$variable, correlation_df$class_label)
all_clouds  <- c(split(correlation_df$rho_full, cloud_id), split(correlation_df$rho_subkm, cloud_id))
n_not_drawn <- sum(vapply(all_clouds, function(x) sum(!is_shown(x)), numeric(1)))
message("Values beyond the whiskers (not drawn): ", n_not_drawn, " of ", length(unlist(all_clouds)))
