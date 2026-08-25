#!/usr/bin/env Rscript
# Script: fig_5_cor_aus_unscaled.R
# Objective: Reproduce the unscaled SMADI-SPEI correlation figure from precomputed spatial statistics.
# Author: Yi Yu
# Created: 2026-08-17
# Last updated: 2026-08-25
# Inputs: Unscaled correlation GeoTIFFs in 5_spatial_stats/spei_cor_aus and Australian boundary shapefiles.
# Outputs: /g/data/ym05/agri_drought/figures/smadi_spei_cor.{png,pdf,svg}
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au/fig_5_cor_aus_unscaled.R [png|pdf|svg ...]
# Dependencies: R packages terra, raster, pals, and viridisLite; Arial font.

suppressPackageStartupMessages({
  library(terra)
  library(raster)
  library(pals)
  library(viridisLite)
})

stats_path  <- "/g/data/ym05/agri_drought/5_spatial_stats/spei_cor_aus"
output_stem <- "/g/data/ym05/agri_drought/figures/smadi_spei_cor"

aus_boundary_file <- "/g/data/yx97/aus_bounds/aus_adm/AUS_adm0.shp"
wheatbelt_file     <- "/g/data/yx97/aus_bounds/grainbelt_bound/joined_belt.shp"

time_scales <- c(1, 3, 6, 12, 24)

correlation_files <- unlist(
  lapply(
    time_scales,
    function(time_scale) {
      file.path(
        stats_path,
        c(
          paste0("smadi_spei_cor_abs_", time_scale, "m.tif"),
          paste0("rsmci_spei_cor_abs_", time_scale, "m.tif"),
          paste0("cor_abs_diff_", time_scale, "m.tif")
        )
      )
    }
  ),
  use.names = FALSE
)

required_files <- c(correlation_files, aus_boundary_file, wheatbelt_file)
missing_files  <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0L) {
  stop(
    paste(
      "Required input files are missing:",
      paste(missing_files, collapse = "\n"),
      sep = "\n"
    ),
    call. = FALSE
  )
}

output_directory <- dirname(output_stem)
if (!dir.exists(output_directory)) {
  dir.create(output_directory, recursive = TRUE)
}

aus_boundary <- terra::vect(aus_boundary_file)
wheatbelt    <- terra::vect(wheatbelt_file)

# Remove boundary detail below the figure's visible map resolution.
boundary_tolerance <- 0.005
aus_boundary_plot  <- terra::simplifyGeom(
  aus_boundary,
  tolerance       = boundary_tolerance,
  preserveTopology = TRUE
)
wheatbelt_plot <- terra::simplifyGeom(
  wheatbelt,
  tolerance       = boundary_tolerance,
  preserveTopology = TRUE
)

# This crop-only WSZ summary intentionally matches the log-scaled figure.
raster_median <- function(raster_data) {
  round(stats::median(raster_data[], na.rm = TRUE), 2)
}

plot_correlation_map <- function(
  raster_data,
  colours,
  value_limits,
  panel_label,
  aus_median,
  wsz_median,
  line_scale
) {
  image(
    raster::raster(raster_data),
    col       = colours,
    zlim      = value_limits,
    xlab      = NA,
    ylab      = NA,
    xaxt      = "n",
    yaxt      = "n",
    useRaster = TRUE
  )
  plot(aus_boundary_plot, add = TRUE, lwd = line_scale)
  plot(wheatbelt_plot, add = TRUE, border = "red", lwd = 3 * line_scale)
  graphics::legend(
    "topleft",
    panel_label,
    cex = 4,
    bty = "n"
  )
  graphics::legend(
    "bottomleft",
    legend = c(
      paste0("AUS median = ", aus_median),
      paste0("WSZ median = ", wsz_median)
    ),
    bty = "n",
    cex = 3
  )
}

open_graphics_device <- function(output_format, output_file) {
  pixel_width  <- 2166
  pixel_height <- 1200
  layout_dpi   <- 72

  if (output_format == "png") {
    grDevices::png(output_file, width = pixel_width, height = pixel_height)
    return(1)
  }

  vector_width  <- pixel_width / layout_dpi
  vector_height <- pixel_height / layout_dpi
  vector_scale  <- 1
  vector_text   <- 12

  if (output_format == "pdf") {
    grDevices::cairo_pdf(
      output_file,
      width               = vector_width,
      height              = vector_height,
      pointsize           = vector_text,
      family              = "Arial",
      fallback_resolution = layout_dpi
    )
  } else if (output_format == "svg") {
    grDevices::svg(
      output_file,
      width     = vector_width,
      height    = vector_height,
      pointsize = vector_text,
      family    = "Arial"
    )
  }

  vector_scale
}

render_figure <- function(output_format) {
  output_file <- paste0(output_stem, ".", output_format)
  line_scale  <- open_graphics_device(output_format, output_file)
  device_open <- TRUE
  on.exit(
    {
      if (device_open) {
        grDevices::dev.off()
      }
    },
    add = TRUE
  )

  layout_matrix <- cbind(
    c(1, 2, 3),
    c(4, 5, 6),
    c(7, 8, 9),
    c(10, 11, 12),
    c(13, 14, 15)
  )

  graphics::layout(layout_matrix)
  graphics::par(
    family = "Arial",
    mar    = c(0.2, 0.2, 0.2, 0.2),
    lwd    = line_scale
  )

  sequential_palette <- viridisLite::viridis(64)
  diverging_palette  <- pals::coolwarm(64)

  for (i in seq_along(time_scales)) {
    time_scale <- time_scales[i]

    message("Plotting correlation maps for the ", time_scale, "-month time scale")

    smadi_correlation <- terra::rast(
      file.path(stats_path, paste0("smadi_spei_cor_abs_", time_scale, "m.tif"))
    )
    rsmci_correlation <- terra::rast(
      file.path(stats_path, paste0("rsmci_spei_cor_abs_", time_scale, "m.tif"))
    )
    correlation_difference <- terra::rast(
      file.path(stats_path, paste0("cor_abs_diff_", time_scale, "m.tif"))
    )

    smadi_wsz      <- terra::crop(smadi_correlation, wheatbelt)
    rsmci_wsz      <- terra::crop(rsmci_correlation, wheatbelt)
    difference_wsz <- terra::crop(correlation_difference, wheatbelt)

    plot_correlation_map(
      raster_data = smadi_correlation,
      colours      = sequential_palette,
      value_limits = c(0, 1),
      panel_label  = paste0("(", letters[i], ")"),
      aus_median   = raster_median(smadi_correlation),
      wsz_median   = raster_median(smadi_wsz),
      line_scale   = line_scale
    )

    plot_correlation_map(
      raster_data = rsmci_correlation,
      colours      = sequential_palette,
      value_limits = c(0, 1),
      panel_label  = paste0("(", letters[i + 5L], ")"),
      aus_median   = raster_median(rsmci_correlation),
      wsz_median   = raster_median(rsmci_wsz),
      line_scale   = line_scale
    )

    plot_correlation_map(
      raster_data = correlation_difference,
      colours      = diverging_palette,
      value_limits = c(-1, 1),
      panel_label  = paste0("(", letters[i + 10L], ")"),
      aus_median   = raster_median(correlation_difference),
      wsz_median   = raster_median(difference_wsz),
      line_scale   = line_scale
    )
  }

  grDevices::dev.off()
  device_open <- FALSE

  message("Figure written to: ", output_file)
}

main <- function(requested_formats) {
  supported_formats <- c("png", "pdf", "svg")

  if (length(requested_formats) == 0L) {
    requested_formats <- "png"
  }

  requested_formats <- unique(tolower(requested_formats))
  invalid_formats    <- setdiff(requested_formats, supported_formats)

  if (length(invalid_formats) > 0L) {
    stop(
      "Unsupported output format(s): ",
      paste(invalid_formats, collapse = ", "),
      ". Choose from: ",
      paste(supported_formats, collapse = ", "),
      call. = FALSE
    )
  }

  for (output_format in requested_formats) {
    render_figure(output_format)
  }
}

main(commandArgs(trailingOnly = TRUE))
