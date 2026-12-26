#!/usr/bin/env Rscript
# Script: scatterplot_utils.R
# Objective: Provide the drawing helpers shared by Figs. S5, S6 and S7: a grid of 12 scatterplots with common axis titles, the agreement metrics and their keys.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-22
# Last updated: 2026-12-22
# Inputs: None; the figure scripts source this file after figure_utils.R.
# Outputs: Constants and helper functions only.
# Usage: source(file.path(get_script_dir(), "scatterplot_utils.R"))
# Dependencies: base R
# Adapted from the original plotting code: fig_s4+s5_scatterplots.R and fig_s6_modis_viirs_scatterplot.R (processing archive).

# Geometry in pixels. The 12 panels keep the size of the original pictures
# (1500 x 1000 pixels), so that the original text sizes apply unchanged. The
# strips hold the axis titles that were added in PowerPoint for the paper.
GRID_WIDTH   <- 1500
GRID_HEIGHT  <- 1000
LEFT_STRIP   <- 40
BOTTOM_STRIP <- 48

# Text sizes relative to the base size that layout() sets for three or more
# rows: text inside the panels and axis titles.
PANEL_TEXT_CEX <- 2
TITLE_CEX      <- 3.97

# Fill and edge of the symbols: NEJM red for the first product and NEJM blue
# for the second, with a light edge that keeps dense clouds readable.
FIRST_COLOUR  <- NEJM_COLOURS[["red"]]
SECOND_COLOUR <- NEJM_COLOURS[["blue"]]
EDGE_COLOUR   <- "grey80"

# Site order of the 12 panels.
SCATTER_SITES <- c("ALP", "CPR", "CUM", "GAP", "GIN", "RIG", "SAM", "TUM", "WAR", "WHR", "WOM", "YNC")

# Agreement of an estimate with a reference: mean difference (bias), standard
# deviation of the differences (unbiased RMSE) and Pearson correlation (R).
compute_agreement <- function(estimate, reference) {
  difference <- estimate - reference
  list(bias = mean(difference), ubrmse = stats::sd(difference), r = stats::cor(estimate, reference))
}

# Write a figure with one scatterplot per site and common axis titles. The
# function draw_panel(site, panel_letter) draws the panel of one site.
save_scatter_grid <- function(file_name, x_title, y_title, draw_panel) {
  draw_grid <- function() {
    panel_ids <- matrix(seq_along(SCATTER_SITES) + 2, nrow = 3, byrow = TRUE)
    layout(
      cbind(c(1, 1, 1, 0), rbind(panel_ids, 2)),
      widths  = c(LEFT_STRIP, rep(GRID_WIDTH / 4, 4)),
      heights = c(rep(GRID_HEIGHT / 3, 3), BOTTOM_STRIP)
    )

    open_strip(LEFT_STRIP, GRID_HEIGHT)
    text(17, GRID_HEIGHT / 2, labels = y_title, srt = 90, cex = TITLE_CEX)
    open_strip(GRID_WIDTH, BOTTOM_STRIP)
    text(GRID_WIDTH / 2, 28, labels = x_title, cex = TITLE_CEX)

    par(mar = c(2.5, 3.5, 1.5, 0.5), mgp = c(3, 1.6, 0))
    for (site_index in seq_along(SCATTER_SITES)) {
      draw_panel(SCATTER_SITES[site_index], letters[site_index])
    }
  }

  save_png(file_name, width = LEFT_STRIP + GRID_WIDTH, height = GRID_HEIGHT + BOTTOM_STRIP, draw = draw_grid)
}

# Open one scatterplot with the same limits on both axes.
open_scatter_panel <- function(limits) {
  plot(NA, xlim = limits, ylim = limits, xlab = NA, ylab = NA, cex.axis = PANEL_TEXT_CEX)
}

# Draw the 1:1 line and the site label with the number of pairs, for example
# "(a) ALP (N = 653)". The label starts at the point label_at, given as x and y.
draw_reference_line_and_label <- function(panel_letter, site, n_pairs, label_at) {
  abline(a = 0, b = 1)
  legend(
    x      = label_at[1],
    y      = label_at[2],
    legend = sprintf("(%s) %s (N = %d)", panel_letter, site, n_pairs),
    bty    = "n",
    cex    = PANEL_TEXT_CEX
  )
}

# Draw the key of one product with its symbol, its name and its metrics. The
# metrics are rounded to two decimals without trailing zeros, as published.
draw_product_key <- function(x, y = NULL, product_name, agreement, symbol, colour) {
  legend(
    x      = x,
    y      = y,
    legend = c(
      product_name,
      paste("Bias =", round(agreement$bias, 2)),
      paste("ubRMSE =", round(agreement$ubrmse, 2)),
      paste("R =", round(agreement$r, 2))
    ),
    pch    = c(symbol, NA, NA, NA),
    col    = c(EDGE_COLOUR, NA, NA, NA),
    pt.bg  = c(colour, NA, NA, NA),
    cex    = PANEL_TEXT_CEX
  )
}

# Draw one panel that compares two products with a reference: the first product
# as red triangles and the second as blue circles on top. The key of the first
# product starts at the point key_at, that of the second stands in the lower
# right corner.
draw_two_product_panel <- function(reference, first, second, product_names, limits, panel_letter, site, label_at, key_at) {
  open_scatter_panel(limits)
  points(reference, first, pch = 24, bg = FIRST_COLOUR, col = EDGE_COLOUR, cex = 2)
  points(reference, second, pch = 21, bg = SECOND_COLOUR, col = EDGE_COLOUR, cex = 2)
  draw_reference_line_and_label(panel_letter, site, length(reference), label_at)

  draw_product_key(
    x            = key_at[1],
    y            = key_at[2],
    product_name = product_names[1],
    agreement    = compute_agreement(first, reference),
    symbol       = 24,
    colour       = FIRST_COLOUR
  )
  draw_product_key(
    x            = "bottomright",
    product_name = product_names[2],
    agreement    = compute_agreement(second, reference),
    symbol       = 21,
    colour       = SECOND_COLOUR
  )
}
