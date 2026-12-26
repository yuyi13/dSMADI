#!/usr/bin/env Rscript
# Script: fig_s8_relaimpo_taylor_aus_weekly_5km.R
# Objective: Plot AUS and WSZ relative-importance maps and distributions for the three SMADI components.
# Author: Yi Yu (yi.yu.phd@gmail.com)
# Created: 2026-08-17
# Last updated: 2026-08-25
# Inputs: AUS relative-importance NetCDF and Australian boundary shapefiles.
# Outputs: /g/data/ym05/agri_drought/figures/relaimpo_taylor_aus_weekly_5km.png
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au/fig_s8_relaimpo_taylor_aus_weekly_5km.R [input_nc] [output_png]
# Dependencies: R packages terra, viridisLite, and ggsci; Arial font.

suppressPackageStartupMessages({
  library(terra)
  library(viridisLite)
})

default_input <- file.path(
  "/g/data/ym05/agri_drought/5_spatial_stats/relative_imp_aus",
  "rel_imp_taylor_aus_weekly_5km.nc"
)
default_output <- file.path(
  "/g/data/ym05/agri_drought/figures",
  "relaimpo_taylor_aus_weekly_5km.png"
)

aus_boundary_file <- "/g/data/yx97/aus_bounds/aus_adm/AUS_adm0.shp"
wheatbelt_file     <- "/g/data/yx97/aus_bounds/grainbelt_bound/joined_belt.shp"

args        <- commandArgs(trailingOnly = TRUE)
input_file  <- if (length(args) >= 1L) args[1] else default_input
output_file <- if (length(args) >= 2L) args[2] else default_output

required_files <- c(input_file, aus_boundary_file, wheatbelt_file)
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

output_directory <- dirname(output_file)
if (!dir.exists(output_directory)) {
  dir.create(output_directory, recursive = TRUE)
}

component_names <- c("rSMCI", "rTCI", "VCI_lag")
nejm_colours    <- ggsci::pal_nejm("default", alpha = 0.6)(8)
regional_colours <- c(
  AUS = unname(nejm_colours[1]),
  WSZ = unname(nejm_colours[2])
)

relative_importance <- suppressWarnings(terra::rast(input_file))
if (terra::nlyr(relative_importance) < length(component_names)) {
  stop("The input raster must contain at least three component layers.", call. = FALSE)
}

relative_importance <- relative_importance[[seq_along(component_names)]]
names(relative_importance) <- component_names

aus_boundary <- terra::vect(aus_boundary_file)
wheatbelt    <- terra::vect(wheatbelt_file)

raster_crs <- terra::crs(relative_importance, proj = TRUE)
if (nzchar(raster_crs) && !terra::same.crs(aus_boundary, raster_crs)) {
  aus_boundary <- terra::project(aus_boundary, raster_crs)
}
if (nzchar(raster_crs) && !terra::same.crs(wheatbelt, raster_crs)) {
  wheatbelt <- terra::project(wheatbelt, raster_crs)
}

# Boundary detail below the 5-km raster resolution is not visible in this figure.
boundary_tolerance <- 0.005
aus_boundary_plot  <- terra::simplifyGeom(
  aus_boundary,
  tolerance        = boundary_tolerance,
  preserveTopology = TRUE
)
wheatbelt_plot <- terra::simplifyGeom(
  wheatbelt,
  tolerance        = boundary_tolerance,
  preserveTopology = TRUE
)

raster_medians <- function(raster_stack, region_boundary = NULL) {
  vapply(
    seq_len(terra::nlyr(raster_stack)),
    function(i) {
      raster_layer <- raster_stack[[i]]
      if (!is.null(region_boundary)) {
        raster_layer <- terra::mask(raster_layer, region_boundary)
      }

      stats::median(
        terra::values(raster_layer, mat = FALSE),
        na.rm = TRUE
      )
    },
    numeric(1)
  )
}

round_medians_to_sum_one <- function(medians, adjustment_index = 2L) {
  rounded_medians <- round(medians, 2)
  rounding_gap    <- round(1 - sum(rounded_medians), 2)

  rounded_medians[adjustment_index] <- round(
    rounded_medians[adjustment_index] + rounding_gap,
    2
  )
  rounded_medians
}

finite_values <- function(raster_data) {
  raster_values <- terra::values(raster_data, mat = FALSE)
  raster_values[is.finite(raster_values)]
}

regional_distribution <- function(raster_data, region_boundary) {
  list(
    AUS = finite_values(raster_data),
    WSZ = finite_values(terra::mask(raster_data, region_boundary))
  )
}

median_labels <- function(aus_median, wsz_median) {
  c(
    sprintf("AUS median = %.2f", aus_median),
    sprintf("WSZ median = %.2f", wsz_median)
  )
}

plot_map_panel <- function(
  raster_data,
  panel_label,
  aus_median,
  wsz_median,
  map_palette
) {
  terra::plot(
    raster_data,
    col    = map_palette,
    range  = c(0, 0.8),
    axes   = FALSE,
    legend = FALSE,
    main   = ""
  )
  plot(aus_boundary_plot, add = TRUE, border = "black", lwd = 0.8)
  plot(wheatbelt_plot, add = TRUE, border = "red", lwd = 1.5)
  graphics::box(lwd = 0.8)

  graphics::legend(
    "topleft",
    legend = panel_label,
    bty    = "n",
    cex    = 2.5
  )
  graphics::legend(
    "bottomleft",
    legend = median_labels(aus_median, wsz_median),
    bty = "n",
    cex = 2.5
  )
}

plot_distribution_panel <- function(
  distribution_data,
  panel_label,
  fill_colours,
  breaks = 30L
) {
  all_values <- unlist(distribution_data, use.names = FALSE)
  data_range <- range(all_values, na.rm = TRUE)
  break_points <- seq(data_range[1], data_range[2], length.out = breaks + 1L)

  graphics::hist(
    distribution_data$AUS,
    breaks   = break_points,
    main     = "",
    xlab     = "",
    ylab     = "",
    xlim     = c(0, 0.8),
    ylim     = c(0, 6e4),
    cex.axis = 2,
    col      = fill_colours["AUS"],
    border   = "black",
    freq     = TRUE
  )
  graphics::hist(
    distribution_data$WSZ,
    breaks = break_points,
    add    = TRUE,
    col    = fill_colours["WSZ"],
    border = "black",
    freq   = TRUE
  )

  graphics::legend(
    "topleft",
    legend = panel_label,
    bty    = "n",
    cex    = 2.5
  )
  graphics::legend(
    "topright",
    legend = c("AUS", "WSZ"),
    fill   = fill_colours[c("AUS", "WSZ")],
    border = "black",
    bty    = "n",
    cex    = 2.5
  )
}

render_figure <- function() {
  grDevices::png(
    output_file,
    width  = 1300,
    height = 800,
    type   = "cairo",
    bg     = "white"
  )
  device_open <- TRUE
  on.exit(
    {
      if (device_open) {
        grDevices::dev.off()
      }
    },
    add = TRUE
  )

  layout_matrix <- cbind(c(1, 2), c(3, 4), c(5, 6))
  graphics::layout(layout_matrix)
  graphics::par(
    family = "Arial",
    mar    = c(2, 2.5, 0.5, 0.5)
  )

  map_palette <- viridisLite::viridis(64)
  aus_medians <- round_medians_to_sum_one(
    raster_medians(relative_importance)
  )
  wsz_medians <- round_medians_to_sum_one(
    raster_medians(relative_importance, wheatbelt)
  )

  for (i in seq_along(component_names)) {
    component_map <- relative_importance[[i]]
    aus_median    <- aus_medians[i]
    wsz_median    <- wsz_medians[i]

    # Match the source figure: cap values above 0.8 but retain the raw lower tail.
    display_map <- terra::ifel(component_map > 0.8, 0.8, component_map)

    plot_map_panel(
      raster_data = display_map,
      panel_label = paste0("(", letters[i], ")"),
      aus_median  = aus_median,
      wsz_median  = wsz_median,
      map_palette = map_palette
    )

    distribution_data <- regional_distribution(display_map, wheatbelt)
    plot_distribution_panel(
      distribution_data = distribution_data,
      panel_label        = paste0("(", letters[i + 3L], ")"),
      fill_colours       = regional_colours
    )
  }

  grDevices::dev.off()
  device_open <- FALSE

  message("Figure written to: ", output_file)
}

render_figure()
