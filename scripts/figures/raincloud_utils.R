#!/usr/bin/env Rscript
# Script: raincloud_utils.R
# Objective: Provide the drawing helpers shared by Fig. 11 and by Figs. S1, S9 to S13, S15 and S16: rain clouds, panel titles, axes with a true minus sign and the key below the panels.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-22
# Last updated: 2026-12-22
# Inputs: None; the figure scripts source this file after figure_utils.R.
# Outputs: Constants and helper functions only.
# Usage: source(file.path(get_script_dir(), "raincloud_utils.R"))
# Dependencies: base R
# Adapted from the original plotting code: 21_supp_figures.R (processing archive).

# Characters outside ASCII are written as escapes (\u2212 minus sign, \u2013 en
# dash), so that the figures look the same in every locale.

# ----------------------------------------------------------------------------
# Constants
# ----------------------------------------------------------------------------

# IGBP class of the 12 OzFlux sites (Table 3 of the paper), in the site order
# that these figures share: first the five towers whose footprint spans mixed
# landscapes, then the seven within dense vegetation (the two groups of Fig. 16).
SITE_IGBP <- c(
  CPR = "SAV", RIG = "CRO", YNC = "CRO", WHR = "EBF", GAP = "GRA", GIN = "WSA",
  CUM = "EBF", SAM = "GRA", WOM = "EBF", TUM = "EBF", ALP = "GRA", WAR = "EBF"
)
SITE_ORDER <- names(SITE_IGBP)

# Opacity of the category colours, the light edge of points, clouds and
# swatches, and the dark line of box plots and whiskers.
FILL_ALPHA  <- 0.6
EDGE_COLOUR <- "grey80"
BOX_COLOUR  <- "grey20"

# Grey edge of light lines and rings: NEJM yellow is too pale to read on white.
LIGHT_EDGE <- "grey50"

# Text size of the panel titles relative to the base text.
TITLE_CEX <- 1.05

# Seed of the jittered points. The points fall as published when the seed is
# set once per figure and the clouds are drawn in the published order.
JITTER_SEED <- 13

# Clouds of at least this many values leave out the values beyond the whiskers.
# Smaller clouds show every value, because each of their points is a site.
MIN_N_FOR_OUTLIER_RULE <- 30

# ----------------------------------------------------------------------------
# Colours, labels and axes
# ----------------------------------------------------------------------------

# Translucent version of one or more colours.
with_alpha <- function(colours, alpha = FILL_ALPHA) {
  grDevices::adjustcolor(colours, alpha.f = alpha)
}

# TRUE for colours whose luminance (sRGB weights) exceeds 0.75; of the NEJM
# palette, only yellow does.
is_light <- function(colours) {
  channels <- grDevices::col2rgb(colours) / 255
  colSums(channels * c(0.2126, 0.7152, 0.0722)) > 0.75
}

# Site code with its IGBP class, for example "CPR (SAV)".
site_label <- function(siteid) {
  paste0(siteid, " (", SITE_IGBP[siteid], ")")
}

# Settings shared by these figures: horizontal axis labels and short ticks. The
# text metric is queried once after the device has opened, because the first
# centred label can otherwise be shifted on the Cairo device.
set_base_style <- function() {
  par(las = 1, mgp = c(2.6, 0.7, 0), tcl = -0.3)
  invisible(strheight("X", units = "inches"))
}

# Axis whose labels carry a true minus sign in place of a hyphen.
minus_axis <- function(side, at, digits = 1, ...) {
  labels <- gsub("-", "\u2212", formatC(at, format = "f", digits = digits), fixed = TRUE)
  axis(side, at = at, labels = labels, ...)
}

# Panel title above the plot region, starting at its left edge.
panel_title <- function(title, cex = TITLE_CEX, line = 0.35) {
  mtext(title, side = 3, line = line, at = par("usr")[1], adj = 0, cex = cex * par("cex"))
}

# ----------------------------------------------------------------------------
# Rain clouds
# ----------------------------------------------------------------------------

# TRUE for the values that a cloud shows: all of them in a small cloud, and
# those within 1.5 times the interquartile range of the quartiles in a cloud of
# at least MIN_N_FOR_OUTLIER_RULE values.
is_shown <- function(x) {
  if (length(x) < MIN_N_FOR_OUTLIER_RULE) {
    return(rep(TRUE, length(x)))
  }
  quartiles <- quantile(x, c(0.25, 0.75), names = FALSE)
  iqr       <- quartiles[2] - quartiles[1]
  x >= quartiles[1] - 1.5 * iqr & x <= quartiles[2] + 1.5 * iqr
}

# Draw one rain cloud at the horizontal position `at`: the rain (jittered
# points with a slim box plot and capped whiskers) on the left and the cloud (a
# half-violin) on the right. The quartiles and the density use all values; the
# points, the whiskers and the extent of the cloud use the shown values only.
# At most max_points values, drawn at random, appear as points.
raincloud <- function(
  x, at, colour, cloud_width = 0.36, offset = 0.14, box_width = 0.07,
  jitter_width = 0.06, max_points = 200, point_cex = 0.9
) {
  quartiles <- quantile(x, c(0.25, 0.5, 0.75), names = FALSE)
  shown     <- x[is_shown(x)]
  low       <- min(shown)
  high      <- max(shown)

  density_curve <- density(x, from = low, to = high, n = 256)
  half_width    <- density_curve$y / max(density_curve$y) * cloud_width
  polygon(
    c(at, at + half_width, at),
    c(low, density_curve$x, high),
    col    = with_alpha(colour),
    border = EDGE_COLOUR,
    lwd    = 1.2
  )

  points_y <- shown
  if (length(points_y) > max_points) {
    points_y <- sample(points_y, max_points)
  }
  box_x <- at - offset
  points(
    box_x + runif(length(points_y), -jitter_width, jitter_width), points_y,
    pch = 21,
    bg  = with_alpha(colour),
    col = EDGE_COLOUR,
    cex = point_cex,
    lwd = 0.7
  )

  # Whiskers with caps, the box from the first to the third quartile and the
  # median line.
  segments(box_x, low, box_x, quartiles[1], col = BOX_COLOUR, lwd = 1.5)
  segments(box_x, quartiles[3], box_x, high, col = BOX_COLOUR, lwd = 1.5)
  segments(box_x - 0.7 * box_width, c(low, high), box_x + 0.7 * box_width, c(low, high), col = BOX_COLOUR, lwd = 1.5)
  rect(box_x - box_width, quartiles[1], box_x + box_width, quartiles[3], border = BOX_COLOUR, col = NA, lwd = 1.5)
  segments(box_x - box_width, quartiles[2], box_x + box_width, quartiles[2], col = BOX_COLOUR, lwd = 2.6, lend = 1)
}

# ----------------------------------------------------------------------------
# Key below the panels
# ----------------------------------------------------------------------------

# Draw one horizontal key over the whole device, in fractions of its width and
# height, centred on centre_x at the height y. The items are spaced by the
# widths of their labels. Every label is aligned by its top, so that labels with
# subscripts share the baseline of plain ones. `type` is "fill" (swatch),
# "line", "linepoint" (line with a point) or "band" (wide line), one for all
# items or one per item; `title` is an optional text in front of the items.
bottom_key <- function(
  labels, colours, y, centre_x = 0.5, type = "fill", cex = 1,
  border = EDGE_COLOUR, gap = 0.028, title = NULL, lwd = 2.4
) {
  old_par <- par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  on.exit(par(old_par))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")

  type         <- rep_len(type, length(labels))
  cap_height   <- strheight("X", cex = cex)
  symbol_width <- ifelse(type == "fill", 0.014, 0.030)
  label_gap    <- 0.008
  label_width  <- vapply(seq_along(labels), function(k) strwidth(labels[k], cex = cex), numeric(1))
  title_width  <- 0
  if (!is.null(title)) {
    title_width <- strwidth(title, cex = cex) + gap * 0.6
  }
  total_width <- title_width + sum(symbol_width + label_gap + label_width) + gap * (length(labels) - 1)

  x <- centre_x - total_width / 2
  if (!is.null(title)) {
    text(x, y + cap_height / 2, title, adj = c(0, 1), cex = cex)
    x <- x + title_width
  }

  for (k in seq_along(labels)) {
    x_end <- x + symbol_width[k]

    if (type[k] == "fill") {
      rect(x, y - cap_height / 2, x_end, y + cap_height / 2, col = colours[k], border = border)
    } else if (type[k] == "band") {
      segments(x, y, x_end, y, col = colours[k], lwd = 8, lend = 1)
    } else {
      # A light line gets the grey edge that it has in the panel.
      if (is_light(colours[k])) {
        segments(x, y, x_end, y, col = LIGHT_EDGE, lwd = lwd + 1.6)
      }
      segments(x, y, x_end, y, col = colours[k], lwd = lwd)
    }

    if (type[k] == "linepoint") {
      if (is_light(colours[k])) {
        points(x + symbol_width[k] / 2, y, pch = 21, bg = colours[k], col = LIGHT_EDGE, cex = 0.8, lwd = 1)
      } else {
        points(x + symbol_width[k] / 2, y, pch = 19, col = colours[k], cex = 0.8)
      }
    }

    text(x_end + label_gap, y + cap_height / 2, labels[k], adj = c(0, 1), cex = cex)
    x <- x_end + label_gap + label_width[k] + gap
  }
}
