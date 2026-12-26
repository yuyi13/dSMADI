#!/usr/bin/env Rscript
# Script: extract_continental_maps.R
# Objective: Extract the source data of the figures that map the whole of Australia: Figs. 4, 5, 14, S2, S3, S4 and S14.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-22
# Last updated: 2026-12-22
# Inputs: <store>/agri_drought/{1_smadi_aus_10amlocal_5km,1_multi_ci_aus/rsmci,5_spatial_stats}; <layers>/aus_bounds/grainbelt_bound/joined_belt.shp (wheat-sheep zone)
# Outputs: fig04_*, fig05_*, fig14_*, figS02_*, figS03_*, figS04_* and figS14_* files in the output folder of step 9.1.
# Usage: Sourced by scripts/analysis/step9.1_extract_figure_source_data.R, which calls the extract_fig*() functions.
# Dependencies: R package terra; functions/extraction_helpers.R; stats, graphics

# Fig. 3 draws an equation and needs no source data.

# ----------------------------------------------------------------------------
# Cells shown by one map panel (Figs. 4, 5, S2, S3 and S4)
# ----------------------------------------------------------------------------

# Each map of the five map grids fills 430 x 396 pixels, so one cell per pixel
# is all that a panel can show. The figure scripts use the same panel size.
FIG04_MAP_COLUMNS <- 430
FIG04_MAP_ROWS    <- 396

# Rows or columns that raster::image() took from a grid with n_cells rows or
# columns when it drew n_drawn of them.
fig04_drawn_index <- function(n_cells, n_drawn) {
  unique(round((seq_len(n_drawn) - 0.5) * n_cells / n_drawn))
}

# Drawn rows or columns that lie at the centres of the n_pixels pixels of a
# map, which are the ones that the graphics device shows.
fig04_pixel_index <- function(n_drawn, n_pixels) {
  ceiling((seq_len(n_pixels) - 0.5) * n_drawn / n_pixels)
}

# Take the cells that one map panel shows. The original code drew the maps
# with raster::image(), which samples a large grid regularly to at most
# 500,000 cells, and the graphics device then shows one cell per pixel. Both
# steps are repeated here, so the stored cells (29% of the 0.05-degree grid)
# give the picture that the whole grid gives. The only exceptions are three of
# the 396 pixel rows, whose centres lie almost exactly between two rows of
# cells: there the device can show either row, depending on the position of
# the panel on the page.
fig04_map_cells <- function(layer) {
  shrink        <- max(1, sqrt(terra::ncell(layer) / 500000))
  drawn_rows    <- fig04_drawn_index(terra::nrow(layer), floor(terra::nrow(layer) / shrink))
  drawn_columns <- fig04_drawn_index(terra::ncol(layer), floor(terra::ncol(layer) / shrink))
  shown_rows    <- drawn_rows[fig04_pixel_index(length(drawn_rows), FIG04_MAP_ROWS)]
  shown_columns <- drawn_columns[fig04_pixel_index(length(drawn_columns), FIG04_MAP_COLUMNS)]

  map_cells <- terra::rast(
    terra::ext(layer),
    nrows = FIG04_MAP_ROWS,
    ncols = FIG04_MAP_COLUMNS,
    crs   = "EPSG:4326"
  )
  shown_cells <- terra::cellFromRowColCombine(layer, shown_rows, shown_columns)
  terra::values(map_cells) <- terra::values(layer, mat = FALSE)[shown_cells]
  map_cells
}

# ----------------------------------------------------------------------------
# Monthly maps (Figs. 4, S2 and S3)
# ----------------------------------------------------------------------------

# Read the 96 monthly files of one index, January 2016 to December 2023, and
# reduce each month to the cells of its panel. The file names start with the
# first day of the month; the function stops when a month is missing, because
# every panel would then move to a wrong place.
fig04_monthly_maps <- function(folder) {
  files    <- sort(list.files(folder, pattern = "^[0-9]{8}_.*\\.nc$", full.names = TRUE))
  months   <- as.Date(substr(basename(files), 1, 8), format = "%Y%m%d")
  expected <- seq(as.Date("2016-01-01"), as.Date("2023-12-01"), by = "month")
  if (!identical(as.character(months), as.character(expected))) {
    stop("Expected one file per month from 2016-01 to 2023-12 in ", folder)
  }

  maps        <- terra::rast(lapply(files, function(file) fig04_map_cells(terra::rast(file))))
  names(maps) <- format(months, "%Y-%m")
  maps
}

# Fig. 4: monthly SMADI after the logarithmic transformation, drawn with 64
# colours from 0 to 1.
extract_fig04 <- function(data_root, layers_root, out_dir) {
  maps <- fig04_monthly_maps(file.path(data_root, "agri_drought", "1_smadi_aus_10amlocal_5km", "monthly_logScaling"))
  write_coded_tif(maps, file.path(out_dir, "fig04_monthly_smadi.tif"), zlim = c(0, 1), n_colours = 64, n_steps = 1)
}

# Fig. S2: monthly rSMCI, drawn with 64 colours from 0 to 1.
extract_figS02 <- function(data_root, layers_root, out_dir) {
  maps <- fig04_monthly_maps(file.path(data_root, "agri_drought", "1_multi_ci_aus", "rsmci", "monthly"))
  write_coded_tif(maps, file.path(out_dir, "figS02_monthly_rsmci.tif"), zlim = c(0, 1), n_colours = 64, n_steps = 1)
}

# Fig. S3: monthly SMADI before the logarithmic transformation, drawn with 64
# colours from 0 to 5. The original code set values above 5 to 5 first.
extract_figS03 <- function(data_root, layers_root, out_dir) {
  maps <- fig04_monthly_maps(file.path(data_root, "agri_drought", "1_smadi_aus_10amlocal_5km", "monthly"))
  maps <- terra::clamp(maps, lower = -Inf, upper = 5, values = TRUE)
  write_coded_tif(maps, file.path(out_dir, "figS03_monthly_smadi_raw.tif"), zlim = c(0, 5), n_colours = 64, n_steps = 1)
}

# ----------------------------------------------------------------------------
# Correlation maps (Figs. 5 and S4)
# ----------------------------------------------------------------------------

# Rows of the two figures and the file name stem of each, and the SPEI time
# scales (months) of the five columns.
FIG05_STEMS  <- c(SMADI = "smadi_spei_cor_abs", rSMCI = "rsmci_spei_cor_abs", difference = "cor_abs_diff")
FIG05_SCALES <- c(1, 3, 6, 12, 24)

# Read the outline of the wheat-sheep zone in the coordinate system of a layer.
# The outline is stored in GDA2020 and the maps in WGS 84.
fig05_read_zone <- function(layers_root, layer) {
  zone <- terra::vect(file.path(layers_root, "aus_bounds", "grainbelt_bound", "joined_belt.shp"))
  terra::project(zone, terra::crs(layer, proj = TRUE))
}

# Write the maps and the printed medians of one correlation figure. The two
# rows with absolute correlations (0 to 1) and the row with their difference
# (-1 to 1) have different colour scales and therefore separate files. The
# medians use every cell of the 0.05-degree grid. The original code cropped
# the maps to the wheat-sheep zone without a mask, so the median printed for
# the zone is that of its bounding box; it is reproduced here.
fig05_write_source_data <- function(folder, layers_root, out_dir, figure_name) {
  panels  <- expand.grid(spei_months = FIG05_SCALES, map = names(FIG05_STEMS), stringsAsFactors = FALSE)
  maps    <- vector("list", nrow(panels))
  medians <- data.frame(panels[, c("map", "spei_months")], median_aus = NA_real_, median_wsz_box = NA_real_)

  for (panel in seq_len(nrow(panels))) {
    file  <- paste0(FIG05_STEMS[[panels$map[panel]]], "_", panels$spei_months[panel], "m.tif")
    layer <- terra::rast(file.path(folder, file))
    zone  <- fig05_read_zone(layers_root, layer)

    medians$median_aus[panel]     <- stats::median(terra::values(layer, mat = FALSE), na.rm = TRUE)
    medians$median_wsz_box[panel] <- stats::median(terra::values(terra::crop(layer, zone), mat = FALSE), na.rm = TRUE)
    maps[[panel]]                 <- fig04_map_cells(layer)
  }

  maps          <- terra::rast(maps)
  names(maps)   <- sprintf("%s_%02d", tolower(panels$map), panels$spei_months)
  is_difference <- panels$map == "difference"

  write_coded_tif(
    maps[[which(!is_difference)]],
    file.path(out_dir, paste0(figure_name, "_absolute_correlations.tif")),
    zlim      = c(0, 1),
    n_colours = 64,
    n_steps   = 1
  )
  write_coded_tif(
    maps[[which(is_difference)]],
    file.path(out_dir, paste0(figure_name, "_correlation_differences.tif")),
    zlim      = c(-1, 1),
    n_colours = 64,
    n_steps   = 1
  )
  write_table(
    medians,
    file.path(out_dir, paste0(figure_name, "_correlation_medians.csv")),
    digits = c(median_aus = 6, median_wsz_box = 6)
  )
}

# Fig. 5: correlations of SMADI and rSMCI with the SPEI.
extract_fig05 <- function(data_root, layers_root, out_dir) {
  folder <- file.path(data_root, "agri_drought", "5_spatial_stats", "spei_cor_aus_logScaling")
  fig05_write_source_data(folder, layers_root, out_dir, "fig05")
}

# Fig. S4: the same for SMADI without the logarithmic transformation. The
# archived maps agree with values above 5 set to 5 before the correlation.
extract_figS04 <- function(data_root, layers_root, out_dir) {
  folder <- file.path(data_root, "agri_drought", "5_spatial_stats", "spei_cor_aus")
  fig05_write_source_data(folder, layers_root, out_dir, "figS04")
}

# ----------------------------------------------------------------------------
# Relative importance of the three components (Figs. 14 and S14)
# ----------------------------------------------------------------------------

FIG14_COMPONENTS <- c("rSMCI", "rTCI", "VCI_lag")

# Read the relative importance of the three components (fractions that sum to
# one) for the whole continent and for the wheat-sheep zone.
fig14_read_importance <- function(data_root, layers_root) {
  importance_file <- file.path(
    data_root, "agri_drought", "5_spatial_stats", "relative_imp_aus", "rel_imp_taylor_aus_weekly_5km.nc"
  )
  importance        <- suppressWarnings(terra::rast(importance_file))[[seq_along(FIG14_COMPONENTS)]]
  names(importance) <- FIG14_COMPONENTS

  list(AUS = importance, WSZ = terra::mask(importance, fig05_read_zone(layers_root, importance)))
}

# Count the values of one layer in the given histogram classes, as hist() does.
fig14_count <- function(layer, breaks) {
  layer_values <- terra::values(layer, mat = FALSE)
  layer_values <- layer_values[is.finite(layer_values)]
  graphics::hist(layer_values, breaks = breaks, plot = FALSE)$counts
}

# Thirty equal classes over the range of all values of a set of layers.
fig14_breaks <- function(layers) {
  limits <- range(terra::values(layers, mat = FALSE), na.rm = TRUE)
  seq(limits[1], limits[2], length.out = 31)
}

# Table of histogram counts for the components and the two regions.
fig14_histogram_table <- function(regions, components, breaks_of) {
  panels <- expand.grid(component = components, region = names(regions), stringsAsFactors = FALSE)
  tables <- vector("list", nrow(panels))

  for (panel in seq_len(nrow(panels))) {
    component       <- panels$component[panel]
    region          <- panels$region[panel]
    breaks          <- breaks_of(component, region)
    tables[[panel]] <- data.frame(
      region    = region,
      component = component,
      lower     = breaks[-length(breaks)],
      upper     = breaks[-1],
      count     = fig14_count(regions[[region]][[component]], breaks)
    )
  }

  do.call(rbind, tables)
}

# Fig. 14: maps of the three components (also used by Fig. S14) and the
# histograms of panels b and c. terra::plotRGB() and terra::plot() draw a
# regular sample of the grid, and the same sample is stored. The histograms
# use all cells; the 30 classes of a region span the values of the three
# components together.
extract_fig14 <- function(data_root, layers_root, out_dir) {
  regions <- fig14_read_importance(data_root, layers_root)
  drawn   <- display_sample(regions$AUS)

  # Values are stored as centres of steps of 0.0001. The colour classes of
  # Fig. S14 are 0.0125 wide and start at 0, so no cell changes its class;
  # the check below stops if one does.
  step      <- 1e-4
  centres   <- (floor(drawn / step) + 0.5) * step
  file_path <- file.path(out_dir, "fig14_relative_importance.tif")
  write_scaled_tif(centres, file_path, scale = step / 2)

  colour_class <- function(layers) {
    image_class(pmin(terra::values(layers, mat = FALSE), 0.8), zlim = c(0, 0.8), n_colours = 64)
  }
  if (!identical(colour_class(drawn), colour_class(terra::rast(file_path)))) {
    stop("Rounding changes the colour class of some cells in ", file_path)
  }

  histograms <- fig14_histogram_table(regions, FIG14_COMPONENTS, function(component, region) {
    fig14_breaks(regions[[region]])
  })
  write_table(histograms, file.path(out_dir, "fig14_histograms.csv"), digits = c(lower = 6, upper = 6))
}

# Fig. S14: histograms and medians of each component. The original code moved
# values above 0.8 to 0.8 for the histograms, whose 30 classes span the values
# of one component; the medians use the unchanged values.
extract_figS14 <- function(data_root, layers_root, out_dir) {
  regions <- fig14_read_importance(data_root, layers_root)
  capped  <- lapply(regions, function(layers) terra::ifel(layers > 0.8, 0.8, layers))

  histograms <- fig14_histogram_table(capped, FIG14_COMPONENTS, function(component, region) {
    fig14_breaks(c(capped$AUS[[component]], capped$WSZ[[component]]))
  })
  write_table(histograms, file.path(out_dir, "figS14_histograms.csv"), digits = c(lower = 6, upper = 6))

  component_medians <- function(layers) {
    apply(terra::values(layers), 2, stats::median, na.rm = TRUE)
  }
  medians <- data.frame(
    component  = FIG14_COMPONENTS,
    median_aus = component_medians(regions$AUS),
    median_wsz = component_medians(regions$WSZ)
  )
  write_table(medians, file.path(out_dir, "figS14_medians.csv"), digits = c(median_aus = 6, median_wsz = 6))
}
