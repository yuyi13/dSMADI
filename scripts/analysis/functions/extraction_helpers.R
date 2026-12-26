#!/usr/bin/env Rscript
# Script: extraction_helpers.R
# Objective: Provide the shared readers and writers of the figure source data extraction (step 9.1).
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-22
# Last updated: 2026-12-22
# Inputs: None; step9.1_extract_figure_source_data.R sources this file before the extraction functions.
# Outputs: Helper functions only.
# Usage: source("scripts/analysis/functions/extraction_helpers.R")
# Dependencies: R package terra, utils

# GeoTIFF options of every source data raster. PHOTOMETRIC=MINISBLACK keeps
# GDAL from tagging three- or four-band byte files as RGB(A) images.
GEOTIFF_OPTIONS <- c("COMPRESS=DEFLATE", "PREDICTOR=2", "ZLEVEL=9", "INTERLEAVE=BAND", "PHOTOMETRIC=MINISBLACK")

# Colour class (0 to n_colours - 1) that graphics::image() gives a value when
# zlim and col are set and breaks are not; values outside zlim get NA, because
# image() leaves them blank.
image_class <- function(values, zlim, n_colours) {
  colour_class <- floor((n_colours - 1e-05) * (values - zlim[1]) / diff(zlim) + 1e-07)
  colour_class[!is.na(colour_class) & (colour_class < 0 | colour_class >= n_colours)] <- NA
  colour_class
}

# Take the cells that terra::image() and raster::image() draw: a regular
# sample of at most maxcell cells. Layers below the limit are returned whole.
display_sample <- function(layer, maxcell = 500000) {
  if (terra::ncell(layer) <= maxcell) {
    return(layer)
  }
  terra::spatSample(layer, size = maxcell, method = "regular", as.raster = TRUE, warn = FALSE)
}

# Encode values as integer codes 1 to n_colours * n_steps. Each cell keeps the
# colour class that image() gives it and is assigned to one of n_steps equal
# steps inside that class, so the decoded value (the centre of the step) is
# drawn in the same colour. With clip = TRUE, values outside zlim are moved to
# the nearest limit first (use it only where the original code did the same);
# otherwise they become NA, as image() leaves them blank.
encode_colour_steps <- function(values, zlim, n_colours = 64, n_steps = 3, clip = FALSE) {
  if (clip) {
    values <- pmin(pmax(values, zlim[1]), zlim[2])
  }
  colour_class  <- image_class(values, zlim, n_colours)
  scaled        <- (values - zlim[1]) / diff(zlim) * n_colours
  step_in_class <- floor((scaled - colour_class) * n_steps)
  step_in_class <- pmin(pmax(step_in_class, 0), n_steps - 1)
  colour_class * n_steps + step_in_class + 1
}

# Write one or more layers as colour-step codes in a compressed GeoTIFF whose
# scale and offset decode them to physical values: terra::rast() returns
# zlim[1] + (code - 0.5) * step. One byte per cell up to 254 codes, two bytes
# above. The stored codes are read back and compared, and the function stops
# when a decoded value would change its colour class.
write_coded_tif <- function(layers, file_path, zlim, n_colours = 64, n_steps = 3, clip = FALSE) {
  n_codes  <- n_colours * n_steps
  step     <- diff(zlim) / n_codes
  is_byte  <- n_codes <= 254
  datatype <- ifelse(is_byte, "INT1U", "INT2U")
  na_flag  <- ifelse(is_byte, 255, 65535)

  code_stack <- terra::rast(layers)
  original   <- terra::values(layers, mat = TRUE)
  codes      <- encode_colour_steps(original, zlim, n_colours, n_steps, clip)
  terra::values(code_stack) <- codes
  names(code_stack)         <- names(layers)

  if (clip) {
    original <- pmin(pmax(original, zlim[1]), zlim[2])
  }
  decoded_class <- image_class(zlim[1] + (codes - 0.5) * step, zlim, n_colours)
  if (!isTRUE(all.equal(c(image_class(original, zlim, n_colours)), c(decoded_class)))) {
    stop("Encoding changes the colour class of some cells: ", file_path)
  }

  # terra divides by the scale and truncates when it writes integers, so the
  # values passed are those of code + 0.25, which store exactly the code.
  terra::writeRaster(
    zlim[1] + (code_stack - 0.25) * step,
    filename  = file_path,
    datatype  = datatype,
    NAflag    = na_flag,
    scale     = step,
    offset    = zlim[1] - 0.5 * step,
    gdal      = GEOTIFF_OPTIONS,
    overwrite = TRUE
  )

  stored <- terra::rast(file_path)
  terra::scoff(stored) <- NULL
  stored_codes <- terra::values(stored, mat = TRUE)
  if (!identical(is.na(c(stored_codes)), is.na(c(codes))) || any(stored_codes != codes, na.rm = TRUE)) {
    stop("Stored codes differ from the intended codes in ", file_path)
  }

  report_file(file_path)
}

# Write class layers (land cover, Koeppen zones, masks) unchanged as bytes.
write_byte_tif <- function(layers, file_path) {
  terra::writeRaster(
    layers,
    filename  = file_path,
    datatype  = "INT1U",
    NAflag    = 255,
    gdal      = GEOTIFF_OPTIONS,
    overwrite = TRUE
  )
  report_file(file_path)
}

# Write physical values as 16-bit integers with a scale, for layers whose
# medians, differences or histograms are computed in the figure script. The
# largest rounding error is half of the scale.
write_scaled_tif <- function(layers, file_path, scale = 1e-4) {
  # terra divides by the scale and truncates towards zero when it writes
  # integers, so a quarter step is added to the rounded integers first.
  codes <- round(layers / scale)
  terra::writeRaster(
    (codes + sign(codes) * 0.25) * scale,
    filename  = file_path,
    datatype  = "INT2S",
    NAflag    = -32768,
    scale     = scale,
    offset    = 0,
    gdal      = GEOTIFF_OPTIONS,
    overwrite = TRUE
  )

  difference <- max(abs(terra::values(terra::rast(file_path), mat = FALSE) - terra::values(layers, mat = FALSE)), na.rm = TRUE)
  if (difference > scale * 0.505) {
    stop("Largest rounding error ", signif(difference, 3), " exceeds the scale ", scale, " in ", file_path)
  }
  report_file(file_path)
}

# Write a table with empty cells for missing values; digits names the columns
# to round, for example c(value = 5).
write_table <- function(table, file_path, digits = NULL) {
  for (column in names(digits)) {
    table[[column]] <- round(table[[column]], digits[[column]])
  }
  utils::write.csv(table, file_path, row.names = FALSE, quote = FALSE, na = "")
  report_file(file_path)
}

# Report the size of a finished file.
report_file <- function(file_path) {
  message("Wrote ", basename(file_path), " (", format(file.size(file_path) / 1e6, digits = 3), " MB)")
  invisible(file_path)
}
