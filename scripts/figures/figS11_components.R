#!/usr/bin/env Rscript
# Script: figS11_components.R
# Objective: Reproduce Fig. S11 of the dSMADI paper: Spearman correlation (R) between weekly tower-derived ESI and rSMCI, rTCI, lagged VCI, the product of rSMCI and rTCI and the full index at the 12 OzFlux tower pixels, with 95% confidence intervals, for (a) 5 km SMADI and (b) 100 m dSMADI.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figS11_component_correlations.csv
# Outputs: scripts/figures/outputs/figS11_components.png
# Usage: Rscript scripts/figures/figS11_components.R
# Dependencies: base R
# Plotting adapted from the original analysis code: 21_supp_figures.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "raincloud_utils.R"))

# Opaque colour that equals `colours` at the given opacity over white. The bars
# lie over grey bands, where a translucent fill would look darker.
opaque_tint <- function(colours, alpha = FILL_ALPHA) {
  channels <- grDevices::col2rgb(colours) / 255
  grDevices::rgb(t(alpha * channels + (1 - alpha)))
}

# The five series in plotting order. The components have the colours of Fig. 16.
VARIABLES       <- c("rsmci", "rtci", "vcilag", "partial", "full")
VARIABLE_LABELS <- expression("rSMCI", "rTCI", "VCI"[lag], "rSMCI" %*% "rTCI", "Full index")
BAR_COLOURS     <- opaque_tint(NEJM_COLOURS[c("blue", "red", "yellow", "purple", "green")])

# The two site groups of Fig. 16, each in the site order of this figure.
SITE_GROUPS <- list(
  "Footprint spanning mixed landscapes"       = c("CPR", "RIG", "YNC", "WHR", "GAP"),
  "Footprint located within dense vegetation" = c("GIN", "CUM", "SAM", "WOM", "TUM", "ALP", "WAR")
)

BAND_COLOUR  <- "grey93"
BRACE_COLOUR <- "#4472C4"

# Height of one margin line in the vertical units of the current panel.
margin_line_height <- function() {
  par("mex") * par("cin")[2] / par("pin")[2] * diff(par("usr")[3:4])
}

# Curly brace that opens downwards over the interval from x_left to x_right,
# with its ends at y_end and its tip at y_tip. The left end rises to the bar,
# the bar runs to the tip, and the right half mirrors the left half.
draw_curly_brace <- function(x_left, x_right, y_end, y_tip) {
  middle <- (x_left + x_right) / 2
  radius <- min((x_right - x_left) / 4, 0.022 * diff(par("usr")[1:2]))
  theta  <- seq(0, pi / 2, length.out = 30)
  half   <- (y_tip - y_end) / 2
  left_x <- c(x_left + radius * (1 - cos(theta)), middle - radius * (1 - cos(rev(theta))))
  left_y <- c(y_end + half * sin(theta), y_tip - half * sin(rev(theta)))
  lines(c(left_x, rev(2 * middle - left_x)), c(left_y, rev(left_y)), col = BRACE_COLOUR, lwd = 1.6, xpd = NA)
}

# Values of one column as a matrix with a row per series and a column per site.
to_matrix <- function(scale_df, column) {
  cell_id <- outer(VARIABLES, SITE_ORDER, paste)
  matrix(scale_df[[column]][match(cell_id, paste(scale_df$variable, scale_df$siteid))], nrow = length(VARIABLES))
}

# One panel: five bars with confidence intervals for each of the 12 sites.
draw_panel <- function(scale_df, title) {
  estimate <- to_matrix(scale_df, "rho_esi_tower")
  ci_low   <- to_matrix(scale_df, "ci_low")
  ci_high  <- to_matrix(scale_df, "ci_high")
  n_weeks  <- to_matrix(scale_df, "n_weeks_esi")[match("full", VARIABLES), ]
  no_names <- rep("", length(SITE_ORDER))

  # The plot region spans the 12 site bands exactly, without a blank strip
  # beside the first and the last site.
  bar_x     <- barplot(estimate, beside = TRUE, plot = FALSE)
  site_x    <- colMeans(bar_x)
  half_band <- (site_x[2] - site_x[1]) / 2
  x_limits  <- c(site_x[1] - half_band, site_x[length(site_x)] + half_band)

  # The first call only sets up the coordinates, so that the grey bands, which
  # mark every second site, lie behind the bars.
  barplot(
    estimate,
    beside    = TRUE,
    col       = NA,
    border    = NA,
    xlim      = x_limits,
    ylim      = c(-1, 1),
    xaxs      = "i",
    yaxt      = "n",
    names.arg = no_names,
    ylab      = "Spearman R with tower ESI"
  )
  usr    <- par("usr")
  shaded <- seq(2, length(SITE_ORDER), by = 2)
  rect(site_x[shaded] - half_band, usr[3], site_x[shaded] + half_band, usr[4], col = BAND_COLOUR, border = NA)
  barplot(
    estimate,
    beside    = TRUE,
    col       = BAR_COLOURS,
    border    = BOX_COLOUR,
    yaxt      = "n",
    names.arg = no_names,
    add       = TRUE,
    lwd       = 0.6
  )
  minus_axis(2, seq(-1, 1, 0.5))
  segments(x_limits[1], 0, x_limits[2], 0, col = "grey40", lend = 1)

  # Whiskers with caps: 95% confidence intervals.
  cap_width <- 0.24
  segments(bar_x, ci_low, bar_x, ci_high, col = BOX_COLOUR, lwd = 1.0)
  segments(bar_x - cap_width, ci_low, bar_x + cap_width, ci_low, col = BOX_COLOUR, lwd = 1.0)
  segments(bar_x - cap_width, ci_high, bar_x + cap_width, ci_high, col = BOX_COLOUR, lwd = 1.0)

  # Site codes, IGBP classes and numbers of weeks below the bands.
  site_text <- sprintf("%s\n(%s)\nN = %d", SITE_ORDER, SITE_IGBP, n_weeks)
  text(site_x, usr[3] - 0.04 * diff(usr[3:4]), site_text, xpd = NA, adj = c(0.5, 1), cex = 0.82)

  # Braces and names of the two site groups above the panel.
  line_height <- margin_line_height()
  for (group_name in names(SITE_GROUPS)) {
    members <- match(SITE_GROUPS[[group_name]], SITE_ORDER)
    x_left  <- site_x[min(members)] - half_band + 0.6
    x_right <- site_x[max(members)] + half_band - 0.6
    draw_curly_brace(x_left, x_right, y_end = usr[4] + 0.15 * line_height, y_tip = usr[4] + 0.95 * line_height)
    text((x_left + x_right) / 2, usr[4] + 1.25 * line_height, group_name, adj = c(0.5, 0), xpd = NA, cex = 0.9)
  }
  panel_title(title, line = 3.0)
}

component_df <- read.csv(source_data_path("figS11_component_correlations.csv"), stringsAsFactors = FALSE)

draw_figure <- function() {
  set_base_style()
  par(mfrow = c(2, 1), cex = 1, mar = c(4.0, 4.6, 4.4, 0.4), oma = c(1.9, 0, 0, 0), mgp = c(3.0, 0.7, 0))

  draw_panel(component_df[component_df$scale == "5km", ], "(a) Components of 5 km SMADI")
  draw_panel(component_df[component_df$scale == "100m", ], "(b) Components of 100 m dSMADI")
  bottom_key(VARIABLE_LABELS, BAR_COLOURS, y = 0.021, cex = 0.95, border = BOX_COLOUR)
}

save_png("figS11_components.png", width = 2600, height = 2480, res = 270, draw = draw_figure)
