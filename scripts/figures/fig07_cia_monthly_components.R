#!/usr/bin/env Rscript
# Script: fig07_cia_monthly_components.R
# Objective: Reproduce Fig. 7: monthly SMADI, dSMADI and their components (rSMCI, rTCI and VCI) in a 0.04-degree window of the Coleambally Irrigation Area, July 2019 to June 2020, with land cover and a Landsat scene of the window.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-03-26
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/fig07_*.tif (eight index files with 12 monthly layers each, fig07_worldcover_10m.tif, fig07_landsat_rgb_20201013.tif)
# Outputs: scripts/figures/outputs/fig07_cia_monthly_components.png
# Usage: Rscript scripts/figures/fig07_cia_monthly_components.R
# Dependencies: R package terra
# Plotting adapted from the original analysis code: fig_10_cia_plot.R and fig_9_multi_ci.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "tile_map_utils.R"))

# The map grid keeps the size of the original PNG (4800 x 3200 pixels) and its
# position on the slide; the margins hold the text and keys added for the paper.
PAGE <- describe_page(
  grid_width = 4800, grid_height = 3200,
  slide_left = 33.67, slide_top = 185.25, slide_width = 735.09,
  left = 125, right = 132, top = 386, bottom = 838
)
TEXT_SIZE <- 13.36

# Rows of the figure from top to bottom: source data file, the index and the
# product named on the left and on the right, and their positions on the slide.
# The rows labelled VCI lag show the VCI of the same month, without a lag, as
# in the published figure.
ROWS <- data.frame(
  file    = c(
    "smadi_5km", "dsmadi_100m", "rsmci_smap_10km", "rsmci_sgrafs_100m",
    "rtci_himawari_2km", "rtci_landsat_100m", "vci_modis_500m", "vci_landsat_100m"
  ),
  index   = c("SMADI", "dSMADI", "rSMCI", "rSMCI", "rTCI", "rTCI", "VCI", "VCI"),
  product = c("Synth.", "Synth.", "SMAP", "S-GRAFS", "Himawari", "Landsat", "MODIS", "Landsat"),
  left_y  = c(217.11, 277.23, 340.74, 401.31, 463.02, 522.40, 584.50, 644.82),
  right_y = c(214.84, 275.43, 338.17, 398.24, 460.77, 522.94, 585.12, 645.81)
)

# All indices span 0 to 1. Dry conditions are red: the ramp is reversed for the
# indices that rise with dryness and kept for VCI, which falls with it.
INDEX_ZLIM      <- c(0, 1)
DRYNESS_COLOURS <- rev(spectral_ramp(64))
VCI_COLOURS     <- spectral_ramp(64)

# WorldCover classes in the key (class codes, names, colours of the ESA map)
# and the classes that occur in the window but are not named in the key.
WORLDCOVER_KEY <- data.frame(
  class  = c(10, 20, 30, 40, 50),
  name   = c("Tree cover", "Shrubland", "Grassland", "Cropland", "Built-up"),
  colour = c("#006400", "#FFBB22", "#FFFF4C", "#F096FF", "#FA0000")
)
WORLDCOVER_OTHER <- data.frame(class = c(60, 80), colour = c("#B4B4B4", "#0064C8"))
WORLDCOVER_ALPHA <- 0.8

# Draw the 8 x 12 panels, one column per month.
draw_index_maps <- function() {
  layers <- lapply(ROWS$file, function(file_name) {
    terra::rast(source_data_path(paste0("fig07_", file_name, ".tif")))
  })

  par(mar = rep(0.2, 4))
  for (month_index in seq_len(12)) {
    for (row_index in seq_len(nrow(ROWS))) {
      colours <- DRYNESS_COLOURS
      if (ROWS$index[row_index] == "VCI") {
        colours <- VCI_COLOURS
      }
      draw_layer(layers[[row_index]][[month_index]], zlim = INDEX_ZLIM, col = colours)
    }
  }
}

# Name the index on the left and the product on the right of each row, and
# frame the row of dSMADI, the index proposed in the paper.
draw_row_labels <- function() {
  is_vci <- ROWS$index == "VCI"
  add_text(PAGE, 22.3, ROWS$left_y[!is_vci], ROWS$index[!is_vci], TEXT_SIZE, srt = 90)
  add_text(PAGE, 22.3, ROWS$left_y[is_vci], expression(VCI[lag]), TEXT_SIZE, srt = 90)
  add_text(PAGE, 779.2, ROWS$right_y, ROWS$product, TEXT_SIZE, srt = 90)
  rect(33.50, 308.65, 769.05, 247.04, lwd = slide_lwd(PAGE, 2.25), ljoin = "mitre")
}

# Two colour bars: the reversed ramp of (d)SMADI, rSMCI and rTCI, and the ramp
# of VCI.
draw_keys <- function() {
  ticks <- seq(0, 1, by = 0.2)
  add_text(PAGE, 177.97, 702.73, "(d)SMADI, rSMCI & rTCI", TEXT_SIZE)
  add_colour_bar(PAGE, c(81.75, 279.77), c(715.39, 722.59), DRYNESS_COLOURS, INDEX_ZLIM, ticks, 732.7, TEXT_SIZE)

  add_text(PAGE, 180.41, 756.05, expression(VCI[lag]), TEXT_SIZE)
  add_colour_bar(PAGE, c(82.41, 279.95), c(772.53, 779.73), VCI_COLOURS, INDEX_ZLIM, ticks, 790.0, TEXT_SIZE)
}

# WorldCover map of the window with the key of its main classes. The colours
# are 20% transparent, as in the original code.
draw_worldcover <- function() {
  worldcover    <- terra::rast(source_data_path("fig07_worldcover_10m.tif"))
  classes       <- c(WORLDCOVER_KEY$class, WORLDCOVER_OTHER$class)
  colours       <- adjustcolor(c(WORLDCOVER_KEY$colour, WORLDCOVER_OTHER$colour), alpha.f = WORLDCOVER_ALPHA)
  class_matrix  <- terra::as.matrix(worldcover, wide = TRUE)
  colour_matrix <- matrix(colours[match(class_matrix, classes)], nrow = nrow(class_matrix))

  add_text(PAGE, 459.30, 688.92, "ESA WorldCover", TEXT_SIZE)
  rasterImage(as.raster(colour_matrix), 411.12, 800.92, 507.84, 700.84, interpolate = FALSE)
  rect(411.12, 800.92, 507.84, 700.84, lwd = slide_lwd(PAGE, 0.13))

  key_y <- seq(715.8, 784.2, length.out = nrow(WORLDCOVER_KEY))
  rect(536.8, key_y + 4.4, 547.4, key_y - 4.4, col = colours[seq_along(key_y)], lwd = slide_lwd(PAGE, 0.5))
  add_text(PAGE, 560.6, key_y, WORLDCOVER_KEY$name, TEXT_SIZE, adj = c(0, 0.5))
}

# True-colour image of the Landsat 8 scene of 13 October 2020. Each band is
# stretched linearly between its 2nd and 98th percentiles and drawn with an
# opacity of 230/255, as plotRGB() did in the original code.
draw_landsat_scene <- function() {
  scene     <- terra::rast(source_data_path("fig07_landsat_rgb_20201013.tif"))
  stretched <- apply(terra::values(scene), 2, function(band) {
    limits <- quantile(band, probs = c(0.02, 0.98), na.rm = TRUE)
    pmin(pmax(255 * (band - limits[1]) / diff(limits), 0), 255)
  })
  colours <- rgb(stretched[, 1], stretched[, 2], stretched[, 3], alpha = 230, maxColorValue = 255)

  add_text(PAGE, 709.65, 688.93, "Landsat true colour", TEXT_SIZE)
  image_raster <- as.raster(matrix(colours, nrow = nrow(scene), byrow = TRUE))
  rasterImage(image_raster, 660.81, 801.86, 758.48, 700.42, interpolate = FALSE)
}

draw_figure <- function() {
  set_map_grid(PAGE, matrix(seq_len(96), nrow = 8))
  draw_index_maps()

  open_annotations(PAGE)
  add_month_titles(PAGE, TEXT_SIZE)
  draw_row_labels()
  draw_keys()
  draw_worldcover()
  draw_landsat_scene()
}

save_png("fig07_cia_monthly_components.png", width = PAGE$width, height = PAGE$height, draw = draw_figure)
