#!/usr/bin/env Rscript
# Script: fig15_relative_importance_tiles.R
# Objective: Reproduce Fig. 15 of the dSMADI paper: histograms of the relative importance of rSMCI, rTCI and lagged VCI to weekly 100 m dSMADI in the tiles of the 12 OzFlux sites, with the pattern of each site ("Shared" or "Bimodal").
# Author: Yi Yu (with assistance from Claude)
# Created: 2025-02-13
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/fig15_relative_importance_histograms.csv
# Outputs: scripts/figures/outputs/fig15_relative_importance_tiles.png
# Usage: Rscript scripts/figures/fig15_relative_importance_tiles.R
# Dependencies: base R
# Plotting adapted from the original analysis code: fig_16_relaimpo_scales.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))

# Geometry in pixels. The 12 panels keep the size of the original picture,
# 1800 pixels wide with three rows of 1400 / 3.3 pixels, so that the original
# text sizes apply unchanged. The strips hold the axis titles and the key that
# were added in PowerPoint for the paper.
PANELS_WIDTH <- 1800
PANEL_HEIGHT <- 1400 / 3.3
LEFT_STRIP   <- 54
FIGURE_SIZE  <- c(width = LEFT_STRIP + PANELS_WIDTH, height = 1405)
BOTTOM_STRIP <- FIGURE_SIZE[["height"]] - 3 * PANEL_HEIGHT

# Text sizes relative to the base size that layout() sets for three or more
# rows: panel text, axis titles and key.
PANEL_TEXT_CEX <- 4
TITLE_CEX      <- 4.76
KEY_CEX        <- 5.34

# NEJM colours with 40% opacity, in the order in which the histograms are drawn
# over each other.
COMPONENT_COLOURS <- c(
  rSMCI   = grDevices::adjustcolor(NEJM_COLOURS[["blue"]], alpha.f = 0.4),
  rTCI    = grDevices::adjustcolor(NEJM_COLOURS[["red"]], alpha.f = 0.4),
  VCI_lag = grDevices::adjustcolor(NEJM_COLOURS[["yellow"]], alpha.f = 0.4)
)

# Qualitative pattern of the histograms at each site, as given in the paper:
# "Shared" where the three components overlap, and "Bimodal" where the lagged
# VCI separates from the other two.
SITE_PATTERNS <- c(
  ALP = "Shared",
  CPR = "Bimodal",
  CUM = "Shared",
  GAP = "Shared",
  GIN = "Bimodal",
  RIG = "Bimodal",
  SAM = "Bimodal",
  TUM = "Shared",
  WAR = "Shared",
  WHR = "Bimodal",
  WOM = "Bimodal",
  YNC = "Bimodal"
)

# Draw the histograms of one site with its label and its pattern in blue.
draw_panel <- function(site_counts, site, panel_letter) {
  plot(NA, xlim = c(0, 0.8), ylim = c(0, 5.5e5), axes = FALSE, xlab = "", ylab = "")
  for (component in names(COMPONENT_COLOURS)) {
    bars <- site_counts[site_counts$component == component, ]
    rect(bars$lower, 0, bars$upper, bars$n_pixels, col = COMPONENT_COLOURS[[component]])
  }
  axis(1, at = seq(0, 0.8, by = 0.2), cex.axis = PANEL_TEXT_CEX)

  # Ticks every 100,000 pixels with labels every 200,000: the original axis left
  # out every other label because the labels overlapped at this text size.
  axis(2, at = seq(0, 5e5, by = 1e5), labels = FALSE)
  axis(2, at = c(0, 2e5, 4e5), labels = c("0e+00", "2e+05", "4e+05"), tick = FALSE, cex.axis = PANEL_TEXT_CEX)
  box(lwd = 1)

  limits     <- par("usr")
  label_x    <- limits[1] + 0.1 * (limits[2] - limits[1])
  label_y    <- limits[4] - 0.05 * (limits[4] - limits[3])
  site_label <- sprintf("(%s) %s ", panel_letter, site)
  text(label_x, label_y, labels = site_label, adj = c(0, 1), cex = PANEL_TEXT_CEX)
  text(
    label_x + strwidth(site_label, cex = PANEL_TEXT_CEX), label_y,
    labels = sprintf("(\"%s\")", SITE_PATTERNS[[site]]),
    adj    = c(0, 1),
    cex    = PANEL_TEXT_CEX,
    col    = "dodgerblue4"
  )
}

# Draw the title of the horizontal axis and the key below the panels.
draw_bottom_strip <- function() {
  open_strip(PANELS_WIDTH, BOTTOM_STRIP)
  text(PANELS_WIDTH / 2, 51, labels = "Relative importance", cex = TITLE_CEX)

  box_left <- c(620.5, 823.5, 1027)
  rect(box_left, 91, box_left + 32, 118.5, col = COMPONENT_COLOURS)
  text(
    c(668.5, 872.5, 1075), c(120, 120, 127.5),
    labels = expression(rSMCI, rTCI, VCI[lag]),
    adj    = c(0, 0),
    cex    = KEY_CEX
  )
}

counts <- utils::read.csv(source_data_path("fig15_relative_importance_histograms.csv"), stringsAsFactors = FALSE)
sites  <- names(SITE_PATTERNS)

draw_figure <- function() {
  panel_ids <- matrix(seq_along(sites) + 2, nrow = 3, byrow = TRUE)
  layout(
    cbind(c(1, 1, 1, 0), rbind(panel_ids, 2)),
    widths  = c(LEFT_STRIP, rep(PANELS_WIDTH / 4, 4)),
    heights = c(rep(PANEL_HEIGHT, 3), BOTTOM_STRIP)
  )

  # Axis titles shared by the 12 panels, and the key.
  open_strip(LEFT_STRIP, 3 * PANEL_HEIGHT)
  text(27, 643, labels = "Number of pixels", srt = 90, cex = TITLE_CEX)
  draw_bottom_strip()

  par(mar = c(2, 6, 3, 2), mgp = c(2, 2.5, 0))
  for (site_index in seq_along(sites)) {
    draw_panel(counts[counts$site == sites[site_index], ], sites[site_index], letters[site_index])
  }
}

save_png(
  "fig15_relative_importance_tiles.png",
  width  = FIGURE_SIZE[["width"]],
  height = FIGURE_SIZE[["height"]],
  draw   = draw_figure
)
