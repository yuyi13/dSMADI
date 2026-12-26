#!/usr/bin/env Rscript
# Script: figS16_decomposition.R
# Objective: Reproduce Fig. S16 of the dSMADI paper: relative importance of rSMCI, rTCI and lagged VCI from the Taylor-series decomposition of the weekly index at the 12 OzFlux tower pixels for six configurations of inputs and spatial support.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figS16_relative_importance_by_configuration.csv
# Outputs: scripts/figures/outputs/figS16_decomposition.png
# Usage: Rscript scripts/figures/figS16_decomposition.R
# Dependencies: base R
# Plotting adapted from the original analysis code: 21_supp_figures.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "raincloud_utils.R"))

# The six configurations, from left to right in each panel.
CONFIGURATION_LABELS <- c(
  smap_5km          = "5 km SMAP",
  sgrafs_5km        = "5 km S-GRAFS",
  sgrafs_fused_5km  = "5 km mean, fused",
  smap_100m         = "100 m SMAP",
  sgrafs_100m       = "100 m S-GRAFS",
  tower             = "Tower"
)

# Components from the bottom to the top of a bar, with the colours of Fig. 16.
COMPONENTS        <- c("rsmci", "rtci", "vcilag")
COMPONENT_LABELS  <- expression("rSMCI", "rTCI", "VCI"[lag])
COMPONENT_COLOURS <- with_alpha(NEJM_COLOURS[c("blue", "red", "yellow")], 0.5)

VALUE_CEX <- 0.66

# Vertical positions of the numbers: the centres of the bar segments. A number
# in a thin segment at the foot or the top of a bar is moved inwards, so that
# the turned text stays inside the bar.
value_positions <- function(importance) {
  centres     <- apply(importance, 2, cumsum) - importance / 2
  text_length <- strwidth("0.00", units = "inches", cex = VALUE_CEX) / par("pin")[2] * diff(par("usr")[3:4])
  half_length <- 0.5 * text_length + 0.008
  pmin(pmax(centres, half_length), 1 - half_length)
}

# One panel: a stacked bar with its three numbers for each configuration.
draw_site_panel <- function(site_df, title, label_y_axis) {
  site_df    <- site_df[match(names(CONFIGURATION_LABELS), site_df$configuration), ]
  importance <- t(as.matrix(site_df[, COMPONENTS]))

  bar_x <- barplot(
    importance,
    col       = COMPONENT_COLOURS,
    border    = "black",
    ylim      = c(0, 1),
    names.arg = rep("", ncol(importance)),
    ylab      = "",
    yaxt      = "n",
    lwd       = 0.7
  )
  if (label_y_axis) {
    axis(2, at = seq(0, 1, 0.5))
  } else {
    axis(2, at = seq(0, 1, 0.5), labels = FALSE)
  }

  text(
    rep(bar_x, each = length(COMPONENTS)), value_positions(importance),
    formatC(importance, format = "f", digits = 2),
    srt = 90,
    cex = VALUE_CEX,
    xpd = NA
  )
  text(bar_x + 0.25, -0.05, unname(CONFIGURATION_LABELS), srt = 45, adj = c(1, 1), xpd = NA, cex = 0.8)
  panel_title(title, cex = 0.95)
}

importance_df <- read.csv(source_data_path("figS16_relative_importance_by_configuration.csv"), stringsAsFactors = FALSE)

draw_figure <- function() {
  set_base_style()
  par(mfrow = c(3, 4), cex = 1, mar = c(5.3, 2.4, 1.8, 0.3), oma = c(1.9, 1.6, 0, 0), mgp = c(2.4, 0.6, 0))

  for (site_index in seq_along(SITE_ORDER)) {
    siteid <- SITE_ORDER[site_index]
    draw_site_panel(
      importance_df[importance_df$siteid == siteid, ],
      title        = paste0("(", letters[site_index], ") ", site_label(siteid)),
      label_y_axis = site_index %in% c(1, 5, 9)
    )
  }

  mtext("Relative importance", side = 2, outer = TRUE, line = 0.4, las = 0, cex = 1)
  bottom_key(COMPONENT_LABELS, COMPONENT_COLOURS, y = 0.018, cex = 1, border = "black", gap = 0.04)
}

save_png("figS16_decomposition.png", width = 2600, height = 2550, res = 270, draw = draw_figure)
