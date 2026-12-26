#!/usr/bin/env Rscript
# Script: fig14_relative_importance_australia.R
# Objective: Reproduce Fig. 14: map of the relative importance of rSMCI, rTCI and VCI_lag as mixed colours with a ternary legend, and histograms for Australia and the wheat-sheep zone.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-03-05
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/fig14_relative_importance.tif, fig14_histograms.csv; outlines in ancillary/
# Outputs: scripts/figures/outputs/fig14_relative_importance_australia.png
# Usage: Rscript scripts/figures/fig14_relative_importance_australia.R
# Dependencies: R package terra
# Plotting adapted from the original analysis code: fig_15.1_relaimpo_plotrgb_custom.R and fig_15.2_relaimpo_legends.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "australia_map_utils.R"))

# Canvas in units of one pixel of the original PNG files (72 dpi), so that the
# original text sizes and line widths apply unchanged. The figure is written
# with two pixels per unit.
CANVAS_WIDTH    <- 1153
CANVAS_HEIGHT   <- 743
PIXELS_PER_UNIT <- 2

# Frames of the three panels in canvas units (left, right, top, bottom), as
# arranged in PowerPoint for the paper.
MAP_FRAME <- c(62, 758, 3, 699)
AUS_FRAME <- c(852.5, 1149, 3, 310)
WSZ_FRAME <- c(852.5, 1149, 394.5, 701.5)

# Colours of the three components in the map and, lighter, in the histograms.
COMPONENT_COLOURS <- c(rSMCI = NEJM_COLOURS[["blue"]], rTCI = "firebrick1", VCI_lag = NEJM_COLOURS[["yellow"]])
HISTOGRAM_COLOURS <- adjustcolor(NEJM_COLOURS[c("blue", "red", "yellow")], alpha.f = 0.4)
COMPONENT_LABELS  <- expression(rSMCI, rTCI, VCI[lag])

# Text size of the letters, names and keys that were added in PowerPoint
# (18 points on the slide), relative to the base size of 12 pixels.
KEY_CEX <- 2.23

# Restrict the next plot to one panel frame.
open_frame <- function(frame) {
  par(
    plt = c(frame[1:2] / CANVAS_WIDTH, 1 - frame[4:3] / CANVAS_HEIGHT),
    new = TRUE
  )
}

# Mix the component colours linearly. Each row of weights holds the relative
# importance of rSMCI, rTCI and VCI_lag, which sum to one.
mix_component_colours <- function(weights) {
  mixed <- weights %*% t(col2rgb(COMPONENT_COLOURS)) / 255
  rgb(255 * pmin(pmax(mixed, 0), 1), maxColorValue = 255)
}

# Panel a: the map of mixed colours. Values below 0, which occur in a few
# cells, are set to 0 before mixing; cells without data stay blank.
draw_importance_map <- function(importance) {
  par(cex = 1.2, mgp = c(3, 1, 0))
  open_frame(MAP_FRAME)
  open_map_panel()

  weights     <- terra::values(importance)
  has_data    <- stats::complete.cases(weights)
  cell_colour <- rep(NA_character_, nrow(weights))
  cell_colour[has_data] <- mix_component_colours(pmin(pmax(weights[has_data, ], 0), 1))

  map_image <- matrix(cell_colour, nrow = terra::nrow(importance), byrow = TRUE)
  rasterImage(map_image, 112, -45, 154, -10, interpolate = FALSE)

  axis(1, cex.axis = 2)
  axis(2, cex.axis = 2, las = 1)
  box()
  draw_outlines(read_australian_coastline(), read_wheat_sheep_zone(), coast_lwd = 2, zone_lwd = 3)
}

# Ternary legend: every point of the triangle has the colour of its mixture,
# with pure rSMCI at the top, rTCI at the left and VCI_lag at the right.
# Positions are canvas units.
draw_ternary_legend <- function(centre_x, top_y, side) {
  bottom_y <- top_y + side * sqrt(3) / 2
  left_x   <- centre_x - side / 2
  right_x  <- centre_x + side / 2

  # Weights on a grid of 350 x 350 points; those outside the triangle have a
  # negative weight and stay blank.
  grid_position <- seq(0, 1, length.out = 350)
  grid          <- expand.grid(x = grid_position, height = rev(grid_position))
  vci_weight    <- grid$x - 0.5 * grid$height
  weights       <- cbind(grid$height, 1 - grid$height - vci_weight, vci_weight)
  is_inside     <- rowSums(weights < 0) == 0
  grid_colour   <- rep(NA_character_, nrow(grid))
  grid_colour[is_inside] <- mix_component_colours(weights[is_inside, ])

  rasterImage(matrix(grid_colour, nrow = 350, byrow = TRUE), left_x, bottom_y, right_x, top_y, interpolate = FALSE)
  polygon(c(left_x, right_x, centre_x), c(bottom_y, bottom_y, top_y), border = "black", lwd = 1.8)

  # Scale of rSMCI on the right side, rTCI on the left side and VCI_lag along
  # the bottom, each from 0.2 to 1.0.
  steps       <- seq(0.2, 1, by = 0.2)
  step_labels <- sprintf("%.1f", steps)
  scale_cex   <- 1.55
  text(
    right_x - steps * side / 2, bottom_y - steps * (bottom_y - top_y),
    labels = step_labels, adj = c(0, 0.5), cex = scale_cex
  )
  text(
    centre_x - steps * side / 2, top_y + steps * (bottom_y - top_y),
    labels = step_labels, adj = c(1, 0.5), srt = -60, cex = scale_cex
  )
  text(
    left_x + steps * side, bottom_y,
    labels = step_labels, adj = c(1, 0.5), srt = 60, cex = scale_cex
  )
}

# Panel letter, key of the wheat-sheep zone and ternary legend, which were
# added to the map in PowerPoint, at their published positions.
draw_map_keys <- function() {
  par(cex = 1, new = TRUE)
  open_strip(CANVAS_WIDTH, CANVAS_HEIGHT)

  text(102, 33.5, labels = "(a)", cex = KEY_CEX)
  rect(139.8, 86, 171.5, 110.8, border = "red", lwd = 4)
  text(155, c(132.5, 165), labels = c("Wheat-sheep", "zone (WSZ)"), col = "red", cex = KEY_CEX)

  draw_ternary_legend(centre_x = 373, top_y = 502, side = 195)
  text(
    c(373.5, 217.5, 518.5), c(473, 665, 668),
    labels = COMPONENT_LABELS,
    cex    = KEY_CEX
  )
  text(217.5, c(541.5, 574), labels = c("Ternary", "legend"), font = 2, cex = KEY_CEX)
}

# Panels b and c: histograms of the three components in one region.
draw_histogram_panel <- function(histograms, region, panel_title, frame) {
  counts <- histograms[histograms$region == region, ]

  # The histogram picture was reduced to 97.9% on the slide.
  par(cex = 1.5 * 0.979, mgp = c(3, 1, 0))
  open_frame(frame)
  for (component in seq_along(COMPONENT_COLOURS)) {
    classes <- counts[counts$component == names(COMPONENT_COLOURS)[component], ]
    plot(
      as_histogram(classes),
      freq     = TRUE,
      add      = component > 1,
      col      = HISTOGRAM_COLOURS[component],
      border   = "black",
      lwd      = 0.5,
      main     = "",
      xlab     = "",
      ylab     = "Number of Pixels",
      xlim     = c(0, 0.8),
      ylim     = c(0, 1.05 * max(counts$count)),
      cex.axis = 1.2,
      cex.lab  = 1.2
    )
  }

  legend(
    "topright",
    legend = COMPONENT_LABELS,
    fill   = HISTOGRAM_COLOURS,
    border = "black",
    bty    = "n",
    cex    = 1.2
  )
  box()
  limits <- par("usr")
  text(
    limits[1] + 0.05 * diff(limits[1:2]), limits[4] - 0.05 * diff(limits[3:4]),
    labels = panel_title,
    adj    = c(0, 1),
    cex    = 1.2
  )
}

importance <- terra::rast(source_data_path("fig14_relative_importance.tif"))
histograms <- read.csv(source_data_path("fig14_histograms.csv"), stringsAsFactors = FALSE)

draw_figure <- function() {
  open_strip(CANVAS_WIDTH, CANVAS_HEIGHT)
  draw_importance_map(importance)
  draw_map_keys()
  draw_histogram_panel(histograms, "AUS", "(b) AUS", AUS_FRAME)
  draw_histogram_panel(histograms, "WSZ", "(c) WSZ", WSZ_FRAME)
}

save_png(
  "fig14_relative_importance_australia.png",
  width  = PIXELS_PER_UNIT * CANVAS_WIDTH,
  height = PIXELS_PER_UNIT * CANVAS_HEIGHT,
  res    = PIXELS_PER_UNIT * 72,
  draw   = draw_figure
)
