#!/usr/bin/env Rscript
# Script: figS08_modis_viirs_annual_difference.R
# Objective: Reproduce Fig. S8 of the dSMADI paper: annual distributions of the daily NDVI difference MCD43A4 (MODIS) minus VNP43IA4 (VIIRS) at CPR, RIG, WHR and YNC in 2016-2023, with the linear trend, its p value, R2 and the number of days.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-07-06
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figS08_daily_modis_minus_viirs_ndvi.csv
# Outputs: scripts/figures/outputs/figS08_modis_viirs_annual_difference.png
# Usage: Rscript scripts/figures/figS08_modis_viirs_annual_difference.R
# Dependencies: base R
# Plotting adapted from the original analysis code: fig_s7_modis_viirs_annual_difference.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))

# Geometry in pixels. The panels keep the size of the original picture (3000 x
# 1800 pixels), so that the original text sizes and line widths apply
# unchanged. The space on the left holds the title of the vertical axis, which
# was added in PowerPoint for the paper.
PLOT_WIDTH  <- 3000
PLOT_HEIGHT <- 1800
LEFT_SPACE  <- 47

# Text sizes relative to the base size that layout() sets for two rows and two
# columns: text of the original code and axis titles added for the paper.
PANEL_TEXT_CEX <- 4
TITLE_CEX      <- 5.9

# One NEJM colour per site: 40% opaque in the violins, 60% in the points and
# 18% in the confidence band of the trend.
SITE_COLOURS <- c(
  CPR = NEJM_COLOURS[["red"]],
  RIG = NEJM_COLOURS[["blue"]],
  WHR = NEJM_COLOURS[["orange"]],
  YNC = NEJM_COLOURS[["green"]]
)

# Largest half-width of a violin and of the point cloud behind it, in years.
VIOLIN_HALF_WIDTH <- 0.24
CLOUD_HALF_WIDTH  <- 0.055

# TRUE for the values inside the Tukey fences: at most 1.5 times the
# interquartile range beyond the quartiles.
is_within_fences <- function(values) {
  quartiles <- stats::quantile(values, probs = c(0.25, 0.75), names = FALSE)
  margin    <- 1.5 * (quartiles[2] - quartiles[1])
  values >= quartiles[1] - margin & values <= quartiles[2] + margin
}

# Draw a violin as the R package vioplot does: a Gaussian kernel density with
# the normal-reference bandwidth at 100 points between the extremes, scaled to
# the same largest width for every year.
draw_violin <- function(values, year, colour) {
  n_values  <- length(values)
  bandwidth <- stats::sd(values) * (4 / (3 * n_values))^(1 / 5)
  levels    <- seq(min(values), max(values), length.out = 100)
  density   <- sapply(levels, function(level) mean(stats::dnorm(level, mean = values, sd = bandwidth)))
  width     <- VIOLIN_HALF_WIDTH * density / max(density)
  polygon(
    c(year - width, rev(year + width)),
    c(levels, rev(levels)),
    col    = grDevices::adjustcolor(colour, alpha.f = 0.4),
    border = colour,
    lwd    = 2.2
  )
}

# Draw the values of one year as points. A fixed sequence spreads them
# sideways, so that the figure is the same in every run.
draw_cloud <- function(values, year, colour) {
  spread <- ((seq_along(values) * 37) %% 101) / 100 - 0.5
  points(
    year + spread * 2 * CLOUD_HALF_WIDTH, values,
    pch = 21,
    bg  = grDevices::adjustcolor(colour, alpha.f = 0.6),
    col = "grey80",
    cex = 2.8,
    lwd = 1.3
  )
}

# Label of the trend: slope with its significance, p value, R2 and number of
# days. Three stars mean p < 0.001, two p < 0.01, one p < 0.05. The signs "="
# and "<" are ordinary text, because plotmath would take them from a symbol
# font whose width differs between machines.
format_trend_label <- function(trend) {
  coefficients <- summary(trend)$coefficients
  p_value      <- coefficients["year", "Pr(>|t|)"]
  slope        <- sprintf("%.4f", coefficients["year", "Estimate"])
  stars        <- c("***", "**", "*", "n.s.")[findInterval(p_value, c(0, 0.001, 0.01, 0.05))]
  p_text       <- if (p_value < 0.001) { " < 0.001" } else { sprintf(" = %.3f", p_value) }
  r_squared    <- sprintf("%.2f", summary(trend)$r.squared)
  n_days       <- stats::nobs(trend)

  as.expression(bquote(paste(
    "slope = ", .(slope), " yr"^-1, " ", .(stars), " | ", italic(p), .(p_text),
    " | R"^2, " = ", .(r_squared), " | N = ", .(n_days)
  )))
}

# Draw one site: the zero line, the confidence band of the trend, a violin and
# a point cloud per year, and the trend line on top.
draw_panel <- function(site_values, site, panel_letter, value_limits) {
  years  <- sort(unique(site_values$year))
  colour <- SITE_COLOURS[[site]]
  trend  <- stats::lm(difference ~ year, data = site_values)
  fitted <- data.frame(year = seq(min(years), max(years), length.out = 100))
  fitted <- cbind(fitted, stats::predict(trend, newdata = fitted, interval = "confidence"))

  plot(NA, xlim = range(years) + c(-0.55, 0.55), ylim = value_limits, xlab = NA, ylab = NA, xaxt = "n", yaxt = "n")
  axis(1, at = years, cex.axis = PANEL_TEXT_CEX)

  # Ticks every 0.05 with labels every 0.10: the original axis left out every
  # other label because the labels overlapped at this text size.
  axis(2, at = seq(-0.15, 0.1, by = 0.05), labels = FALSE)
  axis(2, at = c(-0.15, -0.05, 0.05), tick = FALSE, cex.axis = PANEL_TEXT_CEX)
  abline(h = 0, lty = 2, lwd = 2)
  polygon(
    c(fitted$year, rev(fitted$year)),
    c(fitted$lwr, rev(fitted$upr)),
    col    = grDevices::adjustcolor(colour, alpha.f = 0.18),
    border = NA
  )

  for (year in years) {
    values <- site_values$difference[site_values$year == year]
    draw_violin(values, year, colour)
    draw_cloud(values, year, colour)
  }
  lines(fitted$year, fitted$fit, col = colour, lwd = 4, lty = 2)

  legend("topleft", legend = sprintf("(%s) %s", panel_letter, site), bty = "n", cex = PANEL_TEXT_CEX)
  legend("bottom", legend = format_trend_label(trend), bty = "n", cex = PANEL_TEXT_CEX)
}

daily            <- utils::read.csv(source_data_path("figS08_daily_modis_minus_viirs_ndvi.csv"), stringsAsFactors = FALSE)
daily            <- daily[order(daily$site, daily$date), ]
daily$year       <- as.integer(substr(daily$date, 1, 4))
daily$difference <- daily$ndvi_difference

# Remove the outliers of each site and year, as in the paper.
is_kept <- as.logical(stats::ave(daily$difference, daily$site, daily$year, FUN = is_within_fences))
daily   <- daily[is_kept, ]

draw_figure <- function() {
  # All panels share the value axis: the range of the data with a margin of 8%.
  value_range  <- range(daily$difference)
  value_limits <- value_range + c(-0.08, 0.08) * diff(value_range)
  sites        <- names(SITE_COLOURS)

  # The outer margins are in text lines of 11.95 pixels.
  layout(matrix(seq_along(sites), nrow = 2, byrow = TRUE))
  par(mar = c(7, 7.6, 2.6, 1.8), oma = c(6.2, 1 + LEFT_SPACE / 11.95, 0.5, 0.5), mgp = c(2, 3, 0))
  for (site_index in seq_along(sites)) {
    site <- sites[site_index]
    draw_panel(daily[daily$site == site, ], site, letters[site_index], value_limits)
  }

  # Axis titles shared by the four panels, at positions in pixels.
  title_x <- grconvertX(c(29, LEFT_SPACE + 1500), from = "device", to = "user")
  title_y <- grconvertY(c(900, 1750), from = "device", to = "user")
  text(title_x[1], title_y[1], labels = "MODIS\u2013VIIRS NDVI difference", srt = 90, cex = TITLE_CEX, xpd = NA)
  text(title_x[2], title_y[2], labels = "Time", cex = TITLE_CEX, xpd = NA)
}

save_png(
  "figS08_modis_viirs_annual_difference.png",
  width  = LEFT_SPACE + PLOT_WIDTH,
  height = PLOT_HEIGHT,
  draw   = draw_figure
)
