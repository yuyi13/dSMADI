#!/usr/bin/env Rscript
# Script: fig08_spatial_variability_rainclouds.R
# Objective: Reproduce Fig. 8 of the dSMADI paper: raincloud plots of the spatial variability of the dSMADI and ESI climatologies at the 12 OzFlux sites, each index rescaled by its range over the 12 sites.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-01-27
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/fig08_{violin_outlines,point_sample,box_statistics}.csv
# Outputs: scripts/figures/outputs/fig08_spatial_variability_rainclouds.png
# Usage: Rscript scripts/figures/fig08_spatial_variability_rainclouds.R
# Dependencies: base R
# Plotting adapted from the original analysis code: fig_13_spatial_var_vioplot.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))

# Geometry in pixels. The 12 panels keep the size of the original picture
# (1800 x 1400 pixels), so that the original text sizes and line widths apply
# unchanged. The strips hold the axis titles that were added in PowerPoint for
# the paper.
PANELS_WIDTH  <- 1800
PANELS_HEIGHT <- 1400
LEFT_STRIP    <- 58
BOTTOM_STRIP  <- 57

# Text size of the axis titles, relative to the base size that layout() sets
# for three or more rows.
STRIP_TEXT_CEX <- 5.27

# Horizontal positions: the straight side of each half-violin, the direction in
# which it opens, and the centre of each box plot. The point cloud lies behind
# the box plot.
INDICES     <- c("dSMADI", "ESI")
VIOLIN_AT   <- c(dSMADI = 1, ESI = 2)
VIOLIN_SIDE <- c(dSMADI = -1, ESI = 1)
BOX_AT      <- c(dSMADI = 1.18, ESI = 1.82)

# NEJM colours, 40% opaque in the violins and 30% opaque in the points.
VIOLIN_COLOURS <- c(
  dSMADI = grDevices::adjustcolor(NEJM_COLOURS[["red"]], alpha.f = 0.4),
  ESI    = grDevices::adjustcolor(NEJM_COLOURS[["blue"]], alpha.f = 0.4)
)
POINT_COLOURS <- c(
  dSMADI = grDevices::adjustcolor(NEJM_COLOURS[["red"]], alpha.f = 0.3),
  ESI    = grDevices::adjustcolor(NEJM_COLOURS[["blue"]], alpha.f = 0.3)
)

# Draw one half-violin from its outline: the density curve on the outer side
# and a straight line on the inner side.
draw_half_violin <- function(outline, index) {
  curve_x <- VIOLIN_AT[[index]] + VIOLIN_SIDE[[index]] * outline$half_width
  line_x  <- rep(VIOLIN_AT[[index]], nrow(outline))
  polygon(
    c(curve_x, line_x),
    c(outline$value, rev(outline$value)),
    col    = VIOLIN_COLOURS[[index]],
    border = "grey80",
    lwd    = 3
  )
}

# Draw one box plot from its five statistics: whiskers at most 1.5 times the
# interquartile range beyond the quartiles, without outliers.
draw_box_plot <- function(statistics, index) {
  five_numbers <- unlist(statistics[, c("lower_whisker", "lower_hinge", "median", "upper_hinge", "upper_whisker")])
  bxp(
    list(stats = matrix(five_numbers, ncol = 1), n = statistics$n_pixels, names = ""),
    at        = BOX_AT[[index]],
    add       = TRUE,
    axes      = FALSE,
    outline   = FALSE,
    boxfill   = NA,
    border    = "grey20",
    boxwex    = 0.25,
    staplewex = 0.8,
    whisklty  = 1,
    boxlwd    = 4,
    whisklwd  = 4,
    staplelwd = 4,
    medlwd    = 4
  )
}

outlines   <- utils::read.csv(source_data_path("fig08_violin_outlines.csv"), stringsAsFactors = FALSE)
points_all <- utils::read.csv(source_data_path("fig08_point_sample.csv"), stringsAsFactors = FALSE)
box_stats  <- utils::read.csv(source_data_path("fig08_box_statistics.csv"), stringsAsFactors = FALSE)
sites      <- unique(box_stats$site)

# Rows of one table that belong to one site and one index.
select_rows <- function(table, site, index) {
  table[table$site == site & table$index == index, ]
}

# Draw one site: violins first, then the points, and the box plots on top so
# that their lines stay visible.
draw_panel <- function(site, panel_label) {
  plot(NA, xlim = c(0.5, 2.5), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")

  for (index in INDICES) {
    draw_half_violin(select_rows(outlines, site, index), index)
  }
  for (index in INDICES) {
    cloud <- select_rows(points_all, site, index)
    points(cloud$x, cloud$value, pch = 21, bg = POINT_COLOURS[[index]], col = "grey80", cex = 3, lwd = 1)
  }
  for (index in INDICES) {
    draw_box_plot(select_rows(box_stats, site, index), index)
  }

  axis(1, at = VIOLIN_AT, labels = INDICES, cex.axis = 4)
  axis(2, at = c(0, 0.95), labels = c("Low", "High"), las = 3, cex.axis = 3.5)
  legend("topleft", legend = panel_label, cex = 4, bty = "n")
  box(lwd = 1)
}

draw_figure <- function() {
  panel_ids <- matrix(seq_along(sites) + 2, nrow = 3, byrow = TRUE)
  layout(
    cbind(c(1, 1, 1, 0), rbind(panel_ids, 2)),
    widths  = c(LEFT_STRIP, rep(PANELS_WIDTH / 4, 4)),
    heights = c(rep(PANELS_HEIGHT / 3, 3), BOTTOM_STRIP)
  )

  # Axis titles shared by the 12 panels.
  open_strip(LEFT_STRIP, PANELS_HEIGHT)
  text(23, PANELS_HEIGHT / 2, labels = "Spatial variability", srt = 90, cex = STRIP_TEXT_CEX)
  open_strip(PANELS_WIDTH, BOTTOM_STRIP)
  text(PANELS_WIDTH / 2, 37, labels = "Indices", cex = STRIP_TEXT_CEX)

  par(mar = c(5, 5.5, 0.5, 2), mgp = c(2, 2.5, 0))
  for (site_index in seq_along(sites)) {
    draw_panel(sites[site_index], panel_label = sprintf("(%s) %s", letters[site_index], sites[site_index]))
  }
}

save_png(
  "fig08_spatial_variability_rainclouds.png",
  width  = LEFT_STRIP + PANELS_WIDTH,
  height = PANELS_HEIGHT + BOTTOM_STRIP,
  draw   = draw_figure
)
