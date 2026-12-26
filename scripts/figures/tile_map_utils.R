#!/usr/bin/env Rscript
# Script: tile_map_utils.R
# Objective: Provide the page layout, zoom boxes, colour bars and annotations shared by the figures that map single study tiles (Figs. 6, 7, 9, 10, C1 and D1).
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-22
# Last updated: 2026-12-22
# Inputs: None; the figure scripts pass their own source data.
# Outputs: Helper functions only; the figures are written by the calling scripts.
# Usage: source(file.path(get_script_dir(), "tile_map_utils.R")) after figure_utils.R
# Dependencies: figure_utils.R

# ----------------------------------------------------------------------------
# Page
# ----------------------------------------------------------------------------

# Describe the page of a figure: a grid of map panels that keeps the pixel size
# of the original PNG, so that the original text sizes and line widths apply
# unchanged, and margins around it (in pixels) for the text and keys that were
# added in PowerPoint for the paper. The position and width of the grid on the
# slide (in points) tie the two together: every annotation is given at its
# position on the slide.
describe_page <- function(grid_width, grid_height, slide_left, slide_top, slide_width, left, right, top, bottom) {
  scale <- grid_width / slide_width

  list(
    grid_width  = grid_width,
    grid_height = grid_height,
    left        = left,
    right       = right,
    top         = top,
    bottom      = bottom,
    scale       = scale,
    width       = round(left + grid_width + right),
    height      = round(top + grid_height + bottom),
    x_limits    = slide_left + c(-left, grid_width + right) / scale,
    y_limits    = slide_top + c(-top, grid_height + bottom) / scale
  )
}

# Divide the map grid into equal panels, drawn in the order of panel_numbers.
# layout() reduces the base text size to 0.66, as in the original code, so the
# original values of cex and mar can be used in the panels.
set_map_grid <- function(page, panel_numbers) {
  n_rows        <- nrow(panel_numbers)
  n_columns     <- ncol(panel_numbers)
  layout_matrix <- matrix(0, nrow = n_rows + 2, ncol = n_columns + 2)
  layout_matrix[seq_len(n_rows) + 1, seq_len(n_columns) + 1] <- panel_numbers

  layout(
    layout_matrix,
    widths  = c(page$left, rep(page$grid_width / n_columns, n_columns), page$right),
    heights = c(page$top, rep(page$grid_height / n_rows, n_rows), page$bottom)
  )
}

# ----------------------------------------------------------------------------
# Map panels
# ----------------------------------------------------------------------------

# Draw all cells of a layer as one raster image that fills the panel, without
# axes and without the sampling step of draw_layer(). Cells outside the colour
# classes stay blank.
draw_all_cells <- function(layer, ...) {
  row_order <- rev(seq_len(nrow(layer)))

  image(
    x         = terra::xFromCol(layer, seq_len(ncol(layer))),
    y         = terra::yFromRow(layer, row_order),
    z         = t(terra::as.matrix(layer, wide = TRUE)[row_order, , drop = FALSE]),
    useRaster = TRUE,
    xaxt      = "n",
    yaxt      = "n",
    xlab      = NA,
    ylab      = NA,
    ...
  )
}

# Mark the zoom window on a tile and draw the dashed lines that lead from its
# lower corners to those of the tile, above the panel with the zoomed map.
# Both windows are given as c(xmin, xmax, ymin, ymax).
draw_zoom_window <- function(tile, zoom, lwd = 6) {
  rect(zoom[1], zoom[3], zoom[2], zoom[4], lwd = lwd)
  lines(c(tile[1], zoom[1]), c(tile[3], zoom[3]), lty = 2, lwd = lwd)
  lines(c(tile[2], zoom[2]), c(tile[3], zoom[3]), lty = 2, lwd = lwd)
}

# ----------------------------------------------------------------------------
# Annotations in slide points
# ----------------------------------------------------------------------------

# Lay a transparent plot over the finished maps. Its coordinates are positions
# on the slide in points, with y counted downwards.
open_annotations <- function(page) {
  par(fig = c(0, 1, 0, 1), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  plot.window(xlim = page$x_limits, ylim = rev(page$y_limits), xaxs = "i", yaxs = "i")
}

# Value of cex that gives text of size_pt points on the slide.
slide_cex <- function(page, size_pt) {
  size_pt * page$scale / (par("ps") * par("cex"))
}

# Value of lwd that gives a line of width_pt points on the slide (one unit of
# lwd is 1/96 inch, which is 0.75 pixels on the PNG device).
slide_lwd <- function(page, width_pt) {
  width_pt * page$scale / 0.75
}

# Write text centred on a position of the slide.
add_text <- function(page, x, y, labels, size_pt, ...) {
  text(x, y, labels = labels, cex = slide_cex(page, size_pt), ...)
}

# Horizontal colour bar with zlim[1] at limits_x[1] and zlim[2] at limits_x[2],
# and with the labels centred on label_y. fields::image.plot(), which drew most
# bars of the paper, centres the first and last colour on the limits, so that
# the strip extends half a colour beyond both; extend = FALSE ends it there.
add_colour_bar <- function(
  page, limits_x, y_range, colours, zlim, ticks, label_y, size_pt,
  tick_length = 2.9, extend = TRUE, digits = 1
) {
  old_par <- par(lwd = slide_lwd(page, 0.35), lend = "butt")
  on.exit(par(old_par))

  half_colour <- c(-0.5, 0.5) / (length(colours) - 1) * extend
  x_range     <- limits_x + half_colour * diff(limits_x)

  # The same colours as one raster image underneath hide the hairline gaps that
  # antialiasing leaves between the rectangles of draw_colour_bar().
  rasterImage(as.raster(matrix(colours, nrow = 1)), x_range[1], max(y_range), x_range[2], min(y_range), interpolate = FALSE)

  draw_colour_bar(
    x_range     = x_range,
    y_range     = y_range,
    colours     = colours,
    zlim        = zlim + half_colour * diff(zlim),
    ticks       = ticks,
    labels      = formatC(round(ticks, digits) + 0, format = "f", digits = digits),
    cex         = slide_cex(page, size_pt),
    tick_length = tick_length,
    label_gap   = label_y - max(y_range),
    frame_lwd   = par("lwd")
  )
}

# Brace above x_range with its tip at y_range[1] and its ends at y_range[2]:
# four quarter ellipses joined by two lines, in the proportions of the
# PowerPoint shape (the arcs are 1/12 of the height of the brace wide).
add_brace <- function(page, x_range, y_range, colour, width_pt) {
  angle   <- seq(0, pi / 2, length.out = 30)
  arc_x   <- diff(y_range) / 12
  arc_y   <- diff(y_range) / 2
  centre  <- mean(x_range)
  left_x  <- c(x_range[1] + arc_x * (1 - cos(angle)), centre - arc_x * (1 - sin(angle)))
  left_y  <- c(y_range[2] - arc_y * sin(angle), y_range[1] + arc_y * cos(angle))
  right_x <- 2 * centre - rev(left_x)
  lines(c(left_x, right_x), c(left_y, rev(left_y)), col = colour, lwd = slide_lwd(page, width_pt))
}

# Month titles from July 2019 to June 2020 with a brace and the year above the
# six months of each year, at the positions used on the slides of Figs. 7 and
# C1.
add_month_titles <- function(page, size_pt) {
  month_x <- c(65.23, 125.73, 186.71, 248.64, 309.85, 371.07, 431.80, 492.54, 553.28, 615.69, 676.18, 736.68)
  add_text(page, month_x, 175.2, month.abb[c(7:12, 1:6)], size_pt)
  add_text(page, c(218.40, 584.20), 133.70, c("2019", "2020"), size_pt)

  add_brace(page, c(64.77, 370.73), c(146.07, 163.74), colour = "#4472C4", width_pt = 1.5)
  add_brace(page, c(432.15, 736.25), c(145.71, 162.87), colour = "#4472C4", width_pt = 1.5)
}
