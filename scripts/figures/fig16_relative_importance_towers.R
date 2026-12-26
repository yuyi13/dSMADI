#!/usr/bin/env Rscript
# Script: fig16_relative_importance_towers.R
# Objective: Reproduce Fig. 16 of the dSMADI paper: relative importance of rSMCI, rTCI and lagged VCI to SMADI at the 12 OzFlux towers from the Taylor-series variance decomposition, ordered by the share of the lagged VCI.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-03-17
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/fig16_tower_condition_indices.csv; scripts/analysis/functions/rel_imp_deterministic.R
# Outputs: scripts/figures/outputs/fig16_relative_importance_towers.png
# Usage: Rscript scripts/figures/fig16_relative_importance_towers.R
# Dependencies: base R
# Plotting adapted from the original analysis code: fig_17_relaimpo_stacked.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))

# The decomposition is the function of the analysis code itself, so that the
# figure cannot differ from the method.
source(file.path(get_repo_root(), "scripts", "analysis", "functions", "rel_imp_deterministic.R"))

# Geometry in pixels. The bars keep the size of the original picture (1600 x
# 800 pixels), so that its text sizes apply unchanged. Room on the left and
# above holds the titles and braces that were added in PowerPoint for the
# paper; the empty lower margin of the picture is cut, as in the paper.
BAR_AREA    <- c(left = 57.6, right = 1592.8, top = 57.6, bottom = 684.8)
LEFT_SPACE  <- 24
TOP_SPACE   <- 40
PLOT_WIDTH  <- 1620
PLOT_HEIGHT <- 773

# Text sizes: labels of the original code, titles and key added for the paper.
LABEL_CEX <- 2.5
TITLE_CEX <- 2.6
KEY_CEX   <- 2.8

# NEJM colours with 40% opacity, from the bottom to the top of each bar.
COMPONENT_COLOURS <- grDevices::adjustcolor(NEJM_COLOURS[c("blue", "red", "yellow")], alpha.f = 0.4)

# Segments below this share are too short for a centred label. Their label
# ends just below the top of the segment instead.
SMALL_SEGMENT <- 0.08

# Relative importance of the three components at one tower. SMADI follows from
# the daily indices, with the logarithm of base 40 of the paper.
decompose_site <- function(daily) {
  smadi <- log(daily$rsmci * daily$rtci / daily$vci_lag + 1, base = 40)
  rel_imp_deterministic(c(smadi, daily$rsmci, daily$rtci, daily$vci_lag), method = "taylor")
}

# Round the three shares of a bar to two decimals so that they still sum to
# one: every share is rounded down, then the missing hundredths go to the
# shares with the largest remainders.
round_to_sum <- function(shares) {
  hundredths <- floor(shares * 100 + 1e-8)
  missing    <- as.integer(round(100 - sum(hundredths)))
  receivers  <- order(shares * 100 - hundredths, decreasing = TRUE)[seq_len(missing)]
  hundredths[receivers] <- hundredths[receivers] + 1
  hundredths / 100
}

# Positions of the added elements are given in pixels of the original picture;
# these functions turn them into plot coordinates.
to_plot_x <- function(pixels) {
  grconvertX(pixels + LEFT_SPACE, from = "device", to = "user")
}

to_plot_y <- function(pixels) {
  grconvertY(pixels + TOP_SPACE, from = "device", to = "user")
}

# Draw a brace that opens downwards over the bars of one group. Each quarter
# of its curves is part of an ellipse.
draw_brace <- function(x_left, x_right) {
  y_tip    <- 0.6
  y_line   <- 28.8
  y_end    <- 57.1
  radius   <- 4.7
  x_tip    <- (x_left + x_right) / 2
  angle    <- seq(0, pi / 2, length.out = 20)
  half_x   <- c(x_left + radius * (1 - cos(angle)), x_tip - radius * (1 - sin(angle)))
  half_y   <- c(y_end - (y_end - y_line) * sin(angle), y_tip + (y_line - y_tip) * cos(angle))
  outline  <- list(x = c(half_x, rev(2 * x_tip - half_x)), y = c(half_y, rev(half_y)))
  lines(to_plot_x(outline$x), to_plot_y(outline$y), col = "#4472C4", lwd = 3.5, xpd = NA)
}

# Draw the key of the components in the right margin, read upwards.
draw_component_key <- function() {
  box_bottom  <- c(597, 434.5, 272)
  label_start <- c(557.5, 396, 234)
  label_base  <- c(1586, 1586, 1592.3)
  labels      <- expression(rSMCI, rTCI, VCI[lag])

  rect(to_plot_x(1562.6), to_plot_y(box_bottom), to_plot_x(1585), to_plot_y(box_bottom - 25), col = COMPONENT_COLOURS, xpd = NA)
  text(to_plot_x(label_base), to_plot_y(label_start), labels = labels, adj = c(0, 0), srt = 90, cex = KEY_CEX, xpd = NA)
}

# Decompose the daily indices of each tower and order the towers by the share
# of the lagged VCI, from left to right.
indices    <- utils::read.csv(source_data_path("fig16_tower_condition_indices.csv"), stringsAsFactors = FALSE)
importance <- sapply(split(indices, indices$site), decompose_site)
importance <- importance[, order(importance[3, ], decreasing = TRUE)]

draw_figure <- function() {
  # The png() device has 72 pixels per inch, the unit of the margins.
  par(mai = c(
    PLOT_HEIGHT - TOP_SPACE - BAR_AREA[["bottom"]],
    LEFT_SPACE + BAR_AREA[["left"]],
    TOP_SPACE + BAR_AREA[["top"]],
    PLOT_WIDTH - LEFT_SPACE - BAR_AREA[["right"]]
  ) / 72)

  bar_x <- barplot(
    importance,
    col       = COMPONENT_COLOURS,
    space     = 0.2,
    ylim      = c(0, 1),
    names.arg = rep(NA, ncol(importance)),
    cex.axis  = LABEL_CEX
  )
  text(bar_x, -0.05, labels = colnames(importance), cex = LABEL_CEX, xpd = TRUE)

  # Print the share in the middle of each segment, or at its top when the
  # segment is too short.
  segment_top <- apply(importance, 2, cumsum)
  is_small    <- importance < SMALL_SEGMENT
  label_x     <- bar_x[col(importance)]
  label_y     <- segment_top - ifelse(is_small, 0.01, importance / 2)
  labels      <- sprintf("%.2f", apply(importance, 2, round_to_sum))
  text(label_x[!is_small], label_y[!is_small], labels = labels[!is_small], srt = 90, cex = LABEL_CEX)
  text(label_x[is_small], label_y[is_small], labels = labels[is_small], srt = 90, adj = c(1, 0.5), cex = LABEL_CEX)

  # Titles, braces and key that were added in PowerPoint for the paper.
  text(to_plot_x(-7), to_plot_y(374), labels = "Relative importance", srt = 90, cex = TITLE_CEX, xpd = NA)
  text(to_plot_x(404), to_plot_y(-21), labels = "Footprint spanning mixed landscapes", cex = TITLE_CEX, xpd = NA)
  text(to_plot_x(1126), to_plot_y(-21), labels = "Footprint located within dense vegetation", cex = TITLE_CEX, xpd = NA)
  draw_brace(162.5, 644.1)
  draw_brace(765.2, 1486.3)
  draw_component_key()
}

save_png("fig16_relative_importance_towers.png", width = PLOT_WIDTH, height = PLOT_HEIGHT, draw = draw_figure)
