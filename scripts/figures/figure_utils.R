#!/usr/bin/env Rscript
# Script: figure_utils.R
# Objective: Provide the shared paths, palettes, map helpers and PNG wrapper used by every dSMADI figure script.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-22
# Last updated: 2026-12-22
# Inputs: None; the figure scripts source this file and read their own inputs from scripts/figures/source_data/ and ancillary/.
# Outputs: Helper functions only; figures are written by save_png() into scripts/figures/outputs/.
# Usage: sourced by the figure scripts, which find it from their own path (see the first lines of any of them)
# Dependencies: base R; terra for the map helpers

# ----------------------------------------------------------------------------
# Paths
# ----------------------------------------------------------------------------

# Locate the folder of the running figure script, so that every path works
# whatever the working directory of the caller.
get_script_dir <- function() {
  args     <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)

  if (length(file_arg) == 0) {
    stop("Run the figure scripts with Rscript, for example: Rscript scripts/figures/fig04_monthly_smadi_maps.R")
  }

  # R writes a space in the path of the script as ~+~.
  script_file <- gsub("~+~", " ", sub("^--file=", "", file_arg[1]), fixed = TRUE)
  dirname(normalizePath(script_file, winslash = "/", mustWork = TRUE))
}

# Return the repository root, two levels above scripts/figures/.
get_repo_root <- function() {
  normalizePath(file.path(get_script_dir(), "..", ".."), winslash = "/", mustWork = TRUE)
}

# Return the path of a source data file and stop early with a clear message
# when it is missing, because a missing input is the most likely failure.
source_data_path <- function(...) {
  path <- file.path(get_script_dir(), "source_data", ...)

  if (!file.exists(path)) {
    stop("Missing source data file: ", path)
  }

  path
}

# Return the path of a bundled input in ancillary/ (site table, outlines),
# checked in the same way as the source data.
ancillary_path <- function(...) {
  path <- file.path(get_repo_root(), "ancillary", ...)

  if (!file.exists(path)) {
    stop("Missing ancillary file: ", path)
  }

  path
}

# Return the output path of a figure; outputs/ is ignored by Git, so running a
# script never changes a tracked file.
output_path <- function(file_name) {
  output_dir <- file.path(get_script_dir(), "outputs")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  file.path(output_dir, file_name)
}

# Open a PNG device, run the drawing function and always close the device,
# even when drawing fails. Cairo is used where R has it, because it writes the
# exact sRGB colours of the palettes (the default Quartz device on macOS
# converts them to a display colour profile). Arial is the font of every
# figure; on Linux, fontconfig substitutes a metric-compatible font.
save_png <- function(file_name, width, height, draw, pointsize = 12, res = NA, family = "Arial") {
  path        <- output_path(file_name)
  bitmap_type <- ifelse(isTRUE(capabilities("cairo")), "cairo", getOption("bitmapType"))

  grDevices::png(
    filename  = path,
    width     = width,
    height    = height,
    pointsize = pointsize,
    res       = res,
    family    = family,
    type      = bitmap_type
  )
  on.exit(grDevices::dev.off(), add = TRUE)

  draw()
  message("Wrote ", path)
  invisible(path)
}

# ----------------------------------------------------------------------------
# Colours
# ----------------------------------------------------------------------------

# NEJM palette (ggsci), the colour set of the published figures and of RECAP.
NEJM_COLOURS <- c(
  red    = "#BC3C29",
  blue   = "#0072B5",
  orange = "#E18727",
  green  = "#20854E",
  purple = "#7876B1",
  slate  = "#6F99AD",
  yellow = "#FFDC91",
  pink   = "#EE4C97"
)

# Spectral ramp (ColorBrewer, 11 classes, red to blue). The index maps use the
# reversed ramp, so that dry conditions (high SMADI) are red.
spectral_ramp <- grDevices::colorRampPalette(c(
  "#9E0142", "#D53E4F", "#F46D43", "#FDAE61", "#FEE08B", "#FFFFBF",
  "#E6F598", "#ABDDA4", "#66C2A5", "#3288BD", "#5E4FA2"
))

# Vegetation ramp (ColorBrewer YlGnBu, 9 classes).
vegetation_ramp <- grDevices::colorRampPalette(c(
  "#FFFFD9", "#EDF8B1", "#C7E9B4", "#7FCDBB", "#41B6C4",
  "#1D91C0", "#225EA8", "#253494", "#081D58"
))

# Temperature ramp of the original land surface temperature maps.
temperature_ramp <- grDevices::colorRampPalette(c(
  "white", "darkblue", "darkblue", "blue", "cyan", "yellow", "orange", "red", "darkred"
))

# Diverging ramp "coolwarm" (Moreland, 2009), as provided by the R package
# pals, sampled at 33 colours.
coolwarm_ramp <- grDevices::colorRampPalette(c(
  "#3B4CC0", "#4359CA", "#4C67D5", "#5674DF", "#6180E8", "#6B8DF0", "#7698F5",
  "#81A4FA", "#8CAEFC", "#97B8FE", "#A2C0FD", "#ADC7FB", "#B7CEF7", "#C1D3F2",
  "#CBD7EC", "#D4DAE4", "#DDDDDD", "#E4D7D0", "#EBD2C4", "#EFCBB8", "#F3C2AB",
  "#F6B99F", "#F6AF92", "#F6A586", "#F3987A", "#F08C6E", "#EA7E63", "#E46F57",
  "#DC5F4C", "#D34E41", "#C93B37", "#BE1F2E", "#B40426"
))

# ----------------------------------------------------------------------------
# Maps
# ----------------------------------------------------------------------------

# Draw one raster layer with graphics::image(), as terra::image() and
# raster::image() did in the original code: at most 500,000 regularly sampled
# cells, drawn as one raster image that fills the panel, without axes. The
# argument zlim and the colours decide the class of each cell; cells outside
# zlim stay blank.
draw_layer <- function(layer, ..., add = FALSE) {
  sampled   <- terra::spatSample(layer, size = 500000, method = "regular", as.raster = TRUE, warn = FALSE)
  row_order <- rev(seq_len(nrow(sampled)))

  image(
    x         = terra::xFromCol(sampled, seq_len(ncol(sampled))),
    y         = terra::yFromRow(sampled, row_order),
    z         = t(terra::as.matrix(sampled, wide = TRUE)[row_order, , drop = FALSE]),
    useRaster = TRUE,
    xaxt      = "n",
    yaxt      = "n",
    xlab      = NA,
    ylab      = NA,
    add       = add,
    ...
  )
}

# Outline of the land masses in the Australian map window, from ancillary/.
read_coastline <- function() {
  terra::vect(ancillary_path("australia_coastline.geojson"))
}

# Outline of the Australian wheat-sheep zone, from ancillary/.
read_wheat_sheep_zone <- function() {
  terra::vect(ancillary_path("wheat_sheep_zone.geojson"))
}

# Site table of the 12 OzFlux tiles: names, codes, tower coordinates and
# tile extents.
read_study_sites <- function() {
  read.csv(ancillary_path("study_sites.csv"), stringsAsFactors = FALSE)
}

# ----------------------------------------------------------------------------
# Strips and colour bars
# ----------------------------------------------------------------------------

# Open a strip plot whose coordinates are pixels from its top-left corner. The
# strips hold the titles, row labels and keys that were added in PowerPoint
# for the paper.
open_strip <- function(width, height) {
  par(mar = c(0, 0, 0, 0))
  plot.new()
  plot.window(xlim = c(0, width), ylim = c(height, 0), xaxs = "i", yaxs = "i")
}

# Horizontal colour bar in strip coordinates: the colours fill x_range from
# zlim[1] to zlim[2], with the frame, tick marks and labels below (or above
# when label_side is "top").
draw_colour_bar <- function(
  x_range, y_range, colours, zlim, ticks, labels = ticks, cex = 1,
  tick_length = 5, label_gap = 18, label_side = "bottom", frame_lwd = 1
) {
  edges_x <- seq(x_range[1], x_range[2], length.out = length(colours) + 1)
  rect(edges_x[-length(edges_x)], y_range[1], edges_x[-1], y_range[2], col = colours, border = NA)
  rect(x_range[1], y_range[1], x_range[2], y_range[2], border = "black", lwd = frame_lwd)

  direction <- ifelse(label_side == "bottom", 1, -1)
  base_y    <- ifelse(label_side == "bottom", max(y_range), min(y_range))
  tick_x    <- x_range[1] + (ticks - zlim[1]) / diff(zlim) * diff(x_range)
  segments(tick_x, base_y, tick_x, base_y + direction * tick_length)
  text(tick_x, base_y + direction * label_gap, labels = labels, cex = cex)
}

# Vertical colour bar in strip coordinates: zlim[1] at the bottom, zlim[2] at
# the top, with tick marks and left-aligned labels on the right.
draw_vertical_colour_bar <- function(
  x_range, y_range, colours, zlim, ticks, labels = ticks, cex = 1,
  tick_length = 5, label_gap = 10, frame_lwd = 1
) {
  bottom_y <- max(y_range)
  top_y    <- min(y_range)
  edges_y  <- seq(bottom_y, top_y, length.out = length(colours) + 1)
  rect(x_range[1], edges_y[-length(edges_y)], x_range[2], edges_y[-1], col = colours, border = NA)
  rect(x_range[1], bottom_y, x_range[2], top_y, border = "black", lwd = frame_lwd)

  tick_y <- bottom_y - (ticks - zlim[1]) / diff(zlim) * (bottom_y - top_y)
  segments(max(x_range), tick_y, max(x_range) + tick_length, tick_y)
  text(max(x_range) + label_gap, tick_y, labels = labels, adj = c(0, 0.5), cex = cex)
}
