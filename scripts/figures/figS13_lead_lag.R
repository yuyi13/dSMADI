#!/usr/bin/env Rscript
# Script: figS13_lead_lag.R
# Objective: Reproduce Fig. S13 of the dSMADI paper: lagged Spearman correlations of deseasonalised weekly anomalies, as the median and the interquartile range across sites, between (a) 100 m dSMADI with three vegetation offsets and tower-derived ESI and (b) tower-derived ESI and in-situ soil moisture.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figS13_lagged_correlations.csv
# Outputs: scripts/figures/outputs/figS13_lead_lag.png
# Usage: Rscript scripts/figures/figS13_lead_lag.R
# Dependencies: base R
# Plotting adapted from the original analysis code: 21_supp_figures.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "raincloud_utils.R"))

# Correlations from fewer weeks than this are left out.
MIN_WEEKS <- 40

# The two panels: the pairs of series drawn as curves, their key and the sign
# that turns a correlation into agreement (dSMADI and ESI are expected to
# correlate negatively, ESI and soil moisture positively).
PANELS <- list(
  list(
    pairs     = c("dsmadi_lag14_vs_esi", "dsmadi_lag0_vs_esi", "dsmadi_lagm14_vs_esi"),
    labels    = expression(italic(t) + 14 * " d (published)", italic(t), italic(t) - 14 * " d"),
    key_title = "VCI at",
    title     = "(a) dSMADI and tower ESI",
    x_title   = "Lag (weeks); positive: dSMADI leads ESI",
    sign      = -1
  ),
  list(
    pairs     = c("esi_vs_sm_surface", "esi_vs_sm_root"),
    labels    = c("Surface", "Root zone"),
    key_title = "In-situ SM",
    title     = "(b) Tower ESI and in-situ SM",
    x_title   = "Lag (weeks); positive: ESI leads SM",
    sign      = 1
  )
)
CURVE_COLOURS <- NEJM_COLOURS[c("red", "blue", "yellow")]

# Median and quartiles of the agreement across sites at each lag.
summarise_curve <- function(lag_df, pair, sign) {
  pair_df   <- lag_df[lag_df$pair == pair & is.finite(lag_df$rho) & lag_df$n_weeks >= MIN_WEEKS, ]
  agreement <- split(sign * pair_df$rho, pair_df$lag_weeks)
  data.frame(
    lag    = as.numeric(names(agreement)),
    median = vapply(agreement, median, numeric(1)),
    q25    = vapply(agreement, quantile, numeric(1), probs = 0.25),
    q75    = vapply(agreement, quantile, numeric(1), probs = 0.75)
  )
}

# Interquartile range as a band. The pale yellow band needs a higher opacity to
# show as clearly as the others.
draw_band <- function(curve, colour) {
  band_alpha <- ifelse(is_light(colour), 0.4, 0.15)
  polygon(
    c(curve$lag, rev(curve$lag)),
    c(curve$q25, rev(curve$q75)),
    col    = with_alpha(colour, band_alpha),
    border = NA
  )
}

# Median curve with a point per lag and an open circle at its maximum. A light
# curve gets a grey edge around the line, the points and the circle.
draw_curve <- function(curve, colour) {
  peak <- which.max(curve$median)

  if (is_light(colour)) {
    lines(curve$lag, curve$median, col = LIGHT_EDGE, lwd = 4.0)
    lines(curve$lag, curve$median, col = colour, lwd = 2.4)
    points(curve$lag, curve$median, pch = 21, bg = colour, col = LIGHT_EDGE, cex = 0.8, lwd = 1)
    points(curve$lag[peak], curve$median[peak], pch = 21, bg = "white", col = LIGHT_EDGE, cex = 1.8, lwd = 3.6)
    points(curve$lag[peak], curve$median[peak], pch = 1, col = colour, cex = 1.8, lwd = 2)
  } else {
    lines(curve$lag, curve$median, col = colour, lwd = 2.4)
    points(curve$lag, curve$median, pch = 19, col = colour, cex = 0.8)
    points(curve$lag[peak], curve$median[peak], pch = 21, bg = "white", col = colour, cex = 1.8, lwd = 2)
  }
}

# One panel. All bands are drawn before the curves, so that no band tints a
# curve. The function returns the horizontal centre of the panel as a fraction
# of the device width, where the key of the panel is placed.
draw_panel <- function(lag_df, panel) {
  plot(
    NA,
    xlim = c(-8, 8),
    ylim = c(-0.2, 0.8),
    xaxt = "n",
    yaxt = "n",
    xlab = panel$x_title,
    ylab = "Median agreement across sites"
  )
  minus_axis(1, seq(-8, 8, 2), digits = 0)
  minus_axis(2, seq(-0.2, 0.8, 0.2))
  abline(h = 0, col = "grey40")
  abline(v = 0, col = "grey40")

  curves <- lapply(panel$pairs, function(pair) summarise_curve(lag_df, pair, panel$sign))
  for (curve_index in seq_along(curves)) {
    draw_band(curves[[curve_index]], CURVE_COLOURS[curve_index])
  }
  for (curve_index in seq_along(curves)) {
    draw_curve(curves[[curve_index]], CURVE_COLOURS[curve_index])
  }
  panel_title(panel$title)

  mean(grconvertX(par("usr")[1:2], "user", "ndc"))
}

lag_df <- read.csv(source_data_path("figS13_lagged_correlations.csv"), stringsAsFactors = FALSE)

draw_figure <- function() {
  set_base_style()
  par(mfrow = c(1, 2), cex = 1, mar = c(3.9, 4.4, 1.8, 0.5), oma = c(1.9, 0, 0, 0), mgp = c(2.7, 0.7, 0))

  panel_centres <- vapply(PANELS, function(panel) draw_panel(lag_df, panel), numeric(1))
  for (panel_index in seq_along(PANELS)) {
    panel <- PANELS[[panel_index]]
    bottom_key(
      panel$labels, CURVE_COLOURS[seq_along(panel$pairs)],
      y        = 0.045,
      centre_x = panel_centres[panel_index],
      type     = "linepoint",
      cex      = 0.9,
      title    = panel$key_title,
      gap      = 0.022
    )
  }
}

save_png("figS13_lead_lag.png", width = 2600, height = 1400, res = 290, draw = draw_figure)
