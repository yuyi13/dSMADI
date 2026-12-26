#!/usr/bin/env Rscript
# Script: extract_tile_maps.R
# Objective: Extract the source data of the figures that map single study tiles or the window of the Coleambally Irrigation Area (Figs. 6, 7, 9, 10, C1 and D1).
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-22
# Last updated: 2026-12-22
# Inputs: <store>/agri_drought (index, fusion, ESI and Landsat products); <layers>/EO_collections (SPEI-12 and WorldCover); the visible bands of one Landsat 8 scene, in the folder named by DSMADI_LANDSAT_SCENE_DIR or in <layers>/landsat_satellite_img.
# Outputs: fig06_*, fig07_*, fig09_*, fig10_*, figC1_* and figD1_* (GeoTIFF and CSV) in the source data folder.
# Usage: Sourced by scripts/analysis/step9.1_extract_figure_source_data.R, which calls the functions extract_fig06() to extract_figD1().
# Dependencies: R package terra (built with the NetCDF driver); extraction_helpers.R; stats

# ----------------------------------------------------------------------------
# Helpers of this group
# ----------------------------------------------------------------------------

# Return the only file of a folder whose name matches the pattern, and stop
# when there is none or more than one, so that no panel can silently show
# another date.
tile_maps_find_file <- function(folder, pattern) {
  files <- list.files(folder, pattern = pattern, full.names = TRUE)
  if (length(files) != 1) {
    stop("Expected one file for '", pattern, "' in ", folder, ", found ", length(files))
  }
  files
}

# Read one single-layer product under a given layer name. All products of the
# study tiles are in longitude and latitude; the Himawari files do not say so.
tile_maps_read_layer <- function(file_path, layer_name) {
  layer             <- terra::rast(file_path)
  terra::crs(layer) <- "EPSG:4326"
  names(layer)      <- layer_name
  layer
}

# Rows (or columns) that raster::sampleRegular() takes from n_cells: equal
# steps, rounded to the nearest cell.
tile_maps_sample_positions <- function(n_cells, step) {
  n_sampled <- floor(n_cells / step)
  unique(round(n_cells / n_sampled * (seq_len(n_sampled) - 0.5)))
}

# Take the cells that raster::image() drew in the original code when a layer
# has more than 500,000 cells: 707 x 707 of the 1000 x 1000 cells of a tile.
# terra samples the same tile at 708 x 708 slightly different positions, so
# its sample would not reproduce the published panels cell by cell.
tile_maps_display_sample <- function(layers, maxcell = 500000) {
  if (terra::ncell(layers) <= maxcell) {
    return(layers)
  }

  step    <- sqrt(terra::ncell(layers) / maxcell)
  rows    <- tile_maps_sample_positions(terra::nrow(layers), step)
  columns <- tile_maps_sample_positions(terra::ncol(layers), step)
  sampled <- terra::rast(
    terra::as.array(layers)[rows, columns, , drop = FALSE],
    extent = terra::ext(layers),
    crs    = terra::crs(layers)
  )
  names(sampled) <- names(layers)
  sampled
}

# Write small layers unchanged as 32-bit floating point values. Coding would
# save nothing in windows of a few thousand cells.
tile_maps_write_float_tif <- function(layers, file_path) {
  terra::writeRaster(
    layers,
    filename  = file_path,
    datatype  = "FLT4S",
    gdal      = sub("PREDICTOR=2", "PREDICTOR=3", GEOTIFF_OPTIONS),
    overwrite = TRUE
  )

  original <- terra::values(layers, mat = FALSE)
  stored   <- terra::values(terra::rast(file_path), mat = FALSE)
  if (!identical(is.na(stored), is.na(original)) || any(abs(stored - original) > 1e-6 * pmax(1, abs(original)), na.rm = TRUE)) {
    stop("Stored values differ from the input in ", file_path)
  }
  report_file(file_path)
}

# Write integer layers unchanged as 16-bit integers.
tile_maps_write_integer_tif <- function(layers, file_path) {
  terra::writeRaster(
    layers,
    filename  = file_path,
    datatype  = "INT2S",
    NAflag    = -32768,
    gdal      = GEOTIFF_OPTIONS,
    overwrite = TRUE
  )

  if (!isTRUE(all.equal(terra::values(terra::rast(file_path), mat = FALSE), terra::values(layers, mat = FALSE), tolerance = 0))) {
    stop("Stored values differ from the input in ", file_path)
  }
  report_file(file_path)
}

# ----------------------------------------------------------------------------
# Fig. 6: SPEI-12, SMADI and dSMADI at three tiles in spring 2019
# ----------------------------------------------------------------------------

# Tile (longitude and latitude limits) and zoom window of each site.
FIG06_SITES <- list(
  ridgefield = list(folder = "Ridgefield", tile = c(116.5, 117.5, -32.6, -31.6), zoom = c(116.95, 117.05, -32.50, -32.40)),
  whroo      = list(folder = "Whroo", tile = c(144.2, 145.2, -36.8, -35.8), zoom = c(144.60, 144.70, -36.50, -36.40)),
  yanco      = list(folder = "Yanco", tile = c(146.0, 147.0, -35.3, -34.3), zoom = c(146.05, 146.15, -34.75, -34.65))
)

# Months read for each index. The original code selected SPEI-12 of August to
# October and (d)SMADI of September to November.
FIG06_SPEI_MONTHS  <- as.Date(c("2019-08-01", "2019-09-01", "2019-10-01"))
FIG06_INDEX_MONTHS <- as.Date(c("2019-09-01", "2019-10-01", "2019-11-01"))

# Coarse layers cropped to each tile in full precision; dSMADI as drawn for
# the tile and at 100 m for the zoom window.
extract_fig06 <- function(data_root, layers_root, out_dir) {
  store     <- file.path(data_root, "agri_drought")
  spei      <- terra::rast(file.path(layers_root, "EO_collections", "CEDA", "CHIRPS_GLEAM_amended", "spei12.nc"))
  spei      <- spei[[match(FIG06_SPEI_MONTHS, terra::time(spei))]]
  smadi_dir <- file.path(store, "1_smadi_aus_10amlocal_5km", "monthly_logScaling")
  smadi     <- terra::rast(lapply(format(FIG06_INDEX_MONTHS, "^%Y%m"), function(month) {
    terra::rast(tile_maps_find_file(smadi_dir, month))
  }))
  names(spei)  <- format(FIG06_SPEI_MONTHS, "%Y-%m")
  names(smadi) <- format(FIG06_INDEX_MONTHS, "%Y-%m")

  for (site_name in names(FIG06_SITES)) {
    site       <- FIG06_SITES[[site_name]]
    dsmadi_dir <- file.path(store, "4_smadi_local_logScaling", "S-GRAFS", "monthly", "ubestarfm", site$folder)
    dsmadi     <- terra::rast(lapply(seq_along(FIG06_INDEX_MONTHS), function(month_index) {
      month <- FIG06_INDEX_MONTHS[month_index]
      tile_maps_read_layer(tile_maps_find_file(dsmadi_dir, format(month, "%Y%m")), format(month, "%Y-%m"))
    }))

    tile_maps_write_float_tif(
      terra::crop(spei, terra::ext(site$tile)),
      file.path(out_dir, paste0("fig06_spei12_", site_name, ".tif"))
    )
    tile_maps_write_float_tif(
      terra::crop(smadi, terra::ext(site$tile)),
      file.path(out_dir, paste0("fig06_smadi_5km_", site_name, ".tif"))
    )
    write_coded_tif(
      tile_maps_display_sample(dsmadi),
      file.path(out_dir, paste0("fig06_dsmadi_100m_", site_name, ".tif")),
      zlim = c(0, 1)
    )
    write_coded_tif(
      terra::crop(dsmadi, terra::ext(site$zoom)),
      file.path(out_dir, paste0("fig06_dsmadi_100m_", site_name, "_zoom.tif")),
      zlim = c(0, 1)
    )
  }
}

# ----------------------------------------------------------------------------
# Fig. 7: monthly components in the CIA window
# ----------------------------------------------------------------------------

# Window of the Coleambally Irrigation Area (CIA) and the 12 months shown.
FIG07_WINDOW <- c(146.07, 146.11, -34.74, -34.70)
FIG07_MONTHS <- seq(as.Date("2019-07-01"), as.Date("2020-06-01"), by = "month")

# Folder of each row of the figure. The first two hold monthly products, the
# others daily files (Landsat: one file per overpass).
FIG07_ROW_FOLDERS <- c(
  smadi_5km         = "1_smadi_aus_10amlocal_5km/monthly_logScaling",
  dsmadi_100m       = "4_smadi_local_logScaling/S-GRAFS/monthly/ubestarfm/Yanco",
  rsmci_smap_10km   = "1_multi_ci_aus/rsmci/daily",
  rsmci_sgrafs_100m = "4_multi_ci_local/Yanco/rsmci_grafs/daily",
  rtci_himawari_2km = "1_multi_ci_aus/rtci/daily",
  rtci_landsat_100m = "4_Yanco_validation/ci_raw/rtci_landsat",
  vci_modis_500m    = "1_multi_ci_aus/vci/daily",
  vci_landsat_100m  = "4_Yanco_validation/ci_raw/vci_landsat"
)

# Value of one index in the CIA window for one month: the median of all files
# of the month (function quantile at 0.5, as in the original code), or the
# file itself when there is only one.
fig07_monthly_layer <- function(folder, month) {
  files <- list.files(folder, pattern = format(month, "%Y%m"), full.names = TRUE)
  if (length(files) == 0) {
    stop("No file for ", format(month, "%Y-%m"), " in ", folder)
  }

  window_stack <- terra::crop(terra::rast(files), terra::ext(FIG07_WINDOW))
  if (terra::nlyr(window_stack) > 1) {
    window_stack <- terra::app(window_stack, fun = quantile, probs = 0.5, na.rm = TRUE)
  }
  names(window_stack) <- format(month, "%Y-%m")
  window_stack
}

# WorldCover classes in the CIA window.
fig07_extract_worldcover <- function(layers_root, out_dir) {
  worldcover        <- terra::rast(file.path(layers_root, "EO_collections", "ESA", "WorldCover", "ESA_WorldCover_10m_v200.tif"))
  worldcover        <- terra::crop(worldcover, terra::ext(FIG07_WINDOW))
  names(worldcover) <- "worldcover_class"
  write_byte_tif(worldcover, file.path(out_dir, "fig07_worldcover_10m.tif"))
}

# Red, green and blue surface reflectance of the Landsat 8 scene of 13 October
# 2020 (Geoscience Australia, collection 3), resampled to 0.00025 degrees by
# nearest neighbour as in the original code.
fig07_extract_landsat_scene <- function(layers_root, out_dir) {
  scene_dir <- Sys.getenv("DSMADI_LANDSAT_SCENE_DIR", unset = file.path(layers_root, "landsat_satellite_img"))
  bands     <- c(red = "band04", green = "band03", blue = "band02")
  grid      <- terra::rast(terra::ext(FIG07_WINDOW), resolution = 0.00025, crs = "EPSG:4326")

  scene <- terra::rast(lapply(bands, function(band) {
    band_file <- file.path(scene_dir, paste0("ga_ls8c_nbar_3-1-0_092084_2020-10-13_final_", band, ".tif"))
    terra::project(terra::rast(band_file), grid, method = "near")
  }))
  names(scene) <- names(bands)
  tile_maps_write_integer_tif(scene, file.path(out_dir, "fig07_landsat_rgb_20201013.tif"))
}

# One file per row of the figure with the 12 months as layers, at the native
# grid of the product and in full precision, and the two insets. The daily
# files of rSMCI, rTCI and VCI are not kept in the long-term store; without
# them, this function is the record of how the monthly layers were made in
# December 2026.
extract_fig07 <- function(data_root, layers_root, out_dir) {
  for (row_name in names(FIG07_ROW_FOLDERS)) {
    folder         <- file.path(data_root, "agri_drought", FIG07_ROW_FOLDERS[[row_name]])
    monthly_layers <- lapply(seq_along(FIG07_MONTHS), function(month_index) {
      fig07_monthly_layer(folder, FIG07_MONTHS[month_index])
    })
    tile_maps_write_float_tif(terra::rast(monthly_layers), file.path(out_dir, paste0("fig07_", row_name, ".tif")))
  }

  fig07_extract_worldcover(layers_root, out_dir)
  fig07_extract_landsat_scene(layers_root, out_dir)
}

# ----------------------------------------------------------------------------
# Fig. 9: joint classes of the median ESI and dSMADI
# ----------------------------------------------------------------------------

FIG09_SITES     <- c(ridgefield = "Ridgefield", whroo = "Whroo", yanco = "Yanco")
FIG09_N_CLASSES <- 3

# Class 1 to n_classes of each value by its rank (ties get their mean rank),
# so that the classes hold about the same number of cells.
fig09_rank_class <- function(values, n_classes) {
  scaled_rank <- (rank(values, ties.method = "average") - 1) / (length(values) - 1)
  pmin(floor(scaled_rank * n_classes) + 1, n_classes)
}

# Number of cells and lowest and highest value of each class of one index.
fig09_class_limits <- function(site_name, index_name, values, classes) {
  data.frame(
    site    = site_name,
    index   = index_name,
    class   = seq_len(FIG09_N_CLASSES),
    n_cells = as.vector(tapply(values, classes, length)),
    minimum = as.vector(tapply(values, classes, min)),
    maximum = as.vector(tapply(values, classes, max))
  )
}

# Class map of each tile: (dSMADI class - 1) * 3 + ESI class, and the value
# limits of the classes.
extract_fig09 <- function(data_root, layers_root, out_dir) {
  limits <- list()

  for (site_name in names(FIG09_SITES)) {
    site_dir      <- file.path(data_root, "agri_drought", "5_spatial_stats", "spatial_var_local", FIG09_SITES[[site_name]])
    esi_layer     <- tile_maps_read_layer(file.path(site_dir, "ESI_climatology_median.tif"), "esi")
    dsmadi_layer  <- tile_maps_read_layer(file.path(site_dir, "dSMADI_climatology_median.tif"), "dsmadi")
    esi_values    <- terra::values(esi_layer, mat = FALSE)
    dsmadi_values <- terra::values(dsmadi_layer, mat = FALSE)

    # Only cells with both indices are ranked.
    is_valid     <- is.finite(esi_values) & is.finite(dsmadi_values)
    esi_class    <- fig09_rank_class(esi_values[is_valid], FIG09_N_CLASSES)
    dsmadi_class <- fig09_rank_class(dsmadi_values[is_valid], FIG09_N_CLASSES)

    class_values               <- rep(NA_real_, length(esi_values))
    class_values[is_valid]     <- (dsmadi_class - 1) * FIG09_N_CLASSES + esi_class
    class_layer                <- terra::rast(esi_layer)
    terra::values(class_layer) <- class_values
    names(class_layer)         <- "bivariate_class"
    write_byte_tif(class_layer, file.path(out_dir, paste0("fig09_bivariate_class_", site_name, ".tif")))

    limits[[length(limits) + 1]] <- fig09_class_limits(site_name, "ESI", esi_values[is_valid], esi_class)
    limits[[length(limits) + 1]] <- fig09_class_limits(site_name, "dSMADI", dsmadi_values[is_valid], dsmadi_class)
  }

  write_table(do.call(rbind, limits), file.path(out_dir, "fig09_class_limits.csv"), digits = c(minimum = 6, maximum = 6))
}

# ----------------------------------------------------------------------------
# Fig. 10: weekly dSMADI and ESI in four springs at Yanco
# ----------------------------------------------------------------------------

FIG10_WEEKS     <- as.Date(c("2018-09-21", "2019-09-27", "2020-09-11", "2023-09-22"))
FIG10_ZOOM      <- c(146.05, 146.15, -34.75, -34.65)
FIG10_N_COLOURS <- 64
FIG10_N_STEPS   <- 3

# Stack the four weeks of one index.
fig10_read_weeks <- function(folder) {
  terra::rast(lapply(seq_along(FIG10_WEEKS), function(week_index) {
    week <- FIG10_WEEKS[week_index]
    tile_maps_read_layer(tile_maps_find_file(folder, format(week, "%Y%m%d")), format(week, "%Y-%m-%d"))
  }))
}

# Write the four panels of one row as colour-step codes and return their
# limits. The original call of image() gave no zlim (the limits 0 to 1 were
# passed under another name, which image() ignores), so the colours of each
# panel span the range of its own drawn cells. The codes are therefore scaled
# to that range, with one GeoTIFF scale and offset per layer. ESI was drawn
# as 1 - ESI with the reversed ramp: the classes are taken from 1 - ESI and
# mirrored, so that the file holds ESI.
fig10_write_row <- function(layers, file_path, is_esi) {
  n_codes      <- FIG10_N_COLOURS * FIG10_N_STEPS
  drawn_values <- terra::values(layers, mat = TRUE)
  if (is_esi) {
    drawn_values <- 1 - drawn_values
  }

  codes  <- matrix(NA_real_, nrow = nrow(drawn_values), ncol = ncol(drawn_values))
  limits <- matrix(NA_real_, nrow = ncol(drawn_values), ncol = 2, dimnames = list(NULL, c("minimum", "maximum")))
  for (week_index in seq_len(ncol(drawn_values))) {
    drawn_limits         <- range(drawn_values[, week_index], na.rm = TRUE)
    codes[, week_index]  <- encode_colour_steps(drawn_values[, week_index], drawn_limits, FIG10_N_COLOURS, FIG10_N_STEPS)
    limits[week_index, ] <- drawn_limits
  }
  if (is_esi) {
    codes  <- n_codes + 1 - codes
    limits <- cbind(minimum = 1 - limits[, "maximum"], maximum = 1 - limits[, "minimum"])
  }

  # terra divides by the scale and truncates when it writes integers, so the
  # values passed are those of code + 0.25, which store exactly the code.
  steps    <- (limits[, "maximum"] - limits[, "minimum"]) / n_codes
  physical <- terra::rast(layers)
  terra::values(physical) <- sweep(sweep(codes - 0.25, 2, steps, "*"), 2, limits[, "minimum"], "+")
  names(physical)         <- names(layers)
  terra::writeRaster(
    physical,
    filename  = file_path,
    datatype  = "INT1U",
    NAflag    = 255,
    scale     = steps,
    offset    = limits[, "minimum"] - 0.5 * steps,
    gdal      = GEOTIFF_OPTIONS,
    overwrite = TRUE
  )

  stored               <- terra::rast(file_path)
  terra::scoff(stored) <- NULL
  if (!isTRUE(all.equal(c(terra::values(stored, mat = TRUE)), c(codes), tolerance = 0))) {
    stop("Stored codes differ from the intended codes in ", file_path)
  }
  report_file(file_path)
  limits
}

# Tile and zoom panels of both indices, and the limits of the 16 panels.
extract_fig10 <- function(data_root, layers_root, out_dir) {
  store  <- file.path(data_root, "agri_drought")
  stacks <- list(
    dsmadi = fig10_read_weeks(file.path(store, "4_smadi_local_logScaling", "S-GRAFS", "weekly", "ubestarfm", "Yanco")),
    esi    = fig10_read_weeks(file.path(store, "7_esi_local", "weekly", "Yanco"))
  )
  limits <- list()

  for (index_name in names(stacks)) {
    views <- list(
      tile = tile_maps_display_sample(stacks[[index_name]]),
      zoom = terra::crop(stacks[[index_name]], terra::ext(FIG10_ZOOM))
    )
    for (view_name in names(views)) {
      file_name  <- paste0("fig10_", index_name, "_yanco_", view_name, ".tif")
      row_limits <- fig10_write_row(views[[view_name]], file.path(out_dir, file_name), is_esi = index_name == "esi")
      limits[[length(limits) + 1]] <- data.frame(index = index_name, view = view_name, week = format(FIG10_WEEKS), row_limits)
    }
  }

  write_table(do.call(rbind, limits), file.path(out_dir, "fig10_panel_limits.csv"), digits = c(minimum = 7, maximum = 7))
}

# ----------------------------------------------------------------------------
# Fig. C1: monthly Landsat NDVI, VWI and true colour in the CIA window
# ----------------------------------------------------------------------------

# Read the 12 monthly files of one variable, cropped to the CIA window.
figC1_read_months <- function(folder, file_prefix) {
  lapply(seq_along(FIG07_MONTHS), function(month_index) {
    month <- FIG07_MONTHS[month_index]
    terra::crop(terra::rast(file.path(folder, paste0(file_prefix, format(month, "%Y%m"), ".tif"))), terra::ext(FIG07_WINDOW))
  })
}

# Display values 0 to 255 of one monthly true-colour composite: reflectance
# limited to 0-0.3 and stretched between the 1st and 99th percentiles of each
# band. Decimals are cut off, as rgb() does for a maximum of 255.
figC1_display_colours <- function(composite) {
  composite <- terra::clamp(composite, lower = 0, upper = 0.3, values = TRUE)
  composite <- terra::stretch(composite, minv = 0, maxv = 255, minq = 0.01, maxq = 0.99)
  floor(composite)
}

# NDVI and VWI coded over the limits of their colours (cells outside the
# limits are blank in the figure and are stored as no data), and the display
# colours of the monthly composites.
extract_figC1 <- function(data_root, layers_root, out_dir) {
  store       <- file.path(data_root, "agri_drought", "8_d1650_data", "monthly")
  month_names <- format(FIG07_MONTHS, "%Y-%m")
  ndvi        <- terra::rast(figC1_read_months(file.path(store, "ndvi"), "NDVI_Landsat_monthly_"))
  vwi         <- terra::rast(figC1_read_months(file.path(store, "vwi"), "VWI_Landsat_monthly_"))
  composites  <- terra::rast(lapply(figC1_read_months(file.path(store, "rgb"), "TrueColour_Landsat_monthly_"), figC1_display_colours))

  names(ndvi)       <- month_names
  names(vwi)        <- month_names
  names(composites) <- paste(rep(month_names, each = 3), c("red", "green", "blue"))

  write_coded_tif(ndvi, file.path(out_dir, "figC1_ndvi_landsat.tif"), zlim = c(0, 1))
  write_coded_tif(vwi, file.path(out_dir, "figC1_vwi_landsat.tif"), zlim = c(-0.6, 0.6))
  tile_maps_write_integer_tif(composites, file.path(out_dir, "figC1_true_colour_landsat.tif"))
}

# ----------------------------------------------------------------------------
# Fig. D1: examples of the fused land surface temperature and NDVI
# ----------------------------------------------------------------------------

# Tile folder, date and zoom window of the two examples.
FIGD1_EXAMPLES <- list(
  whroo_20181116 = list(folder = "Whroo", date = "20181116", zoom = c(144.98, 145.08, -36.72, -36.62)),
  yanco_20191214 = list(folder = "Yanco", date = "20191214", zoom = c(146.15, 146.25, -34.75, -34.65))
)

# Products of each variable and the limits to which the original code clipped
# them. The store holds no ESTARFM product of land surface temperature (LST).
FIGD1_VARIABLES <- list(
  lst = list(
    zlim    = c(288, 328),
    folders = c(
      himawari  = "2_himawari_lst_masked",
      landsat   = "legacy_landsat_preprocessing_2024/1_landsat_lst_masked",
      ubestarfm = "3_downscaled_lst"
    )
  ),
  ndvi = list(
    zlim    = c(0.1, 0.6),
    folders = c(
      modis     = "2_modis_ndvi_nbar",
      landsat   = "legacy_landsat_preprocessing_2024/1_landsat_ndvi_masked",
      estarfm   = "3_downscaled_ndvi",
      ubestarfm = "3_downscaled_ndvi_ubestarfm"
    )
  )
)

# Per variable and example: the tile as drawn and the zoom window at 100 m,
# with the products as layers. The ESTARFM NDVI is not kept in the long-term
# store; without it, this function is the record of how the files were made in
# December 2026.
extract_figD1 <- function(data_root, layers_root, out_dir) {
  store <- file.path(data_root, "agri_drought")

  for (variable_name in names(FIGD1_VARIABLES)) {
    variable <- FIGD1_VARIABLES[[variable_name]]
    for (example_name in names(FIGD1_EXAMPLES)) {
      example  <- FIGD1_EXAMPLES[[example_name]]
      products <- terra::rast(lapply(names(variable$folders), function(product) {
        folder <- file.path(store, variable$folders[[product]], example$folder)
        tile_maps_read_layer(tile_maps_find_file(folder, example$date), product)
      }))

      write_coded_tif(
        tile_maps_display_sample(products),
        file.path(out_dir, paste0("figD1_", variable_name, "_", example_name, ".tif")),
        zlim = variable$zlim, clip = TRUE
      )
      write_coded_tif(
        terra::crop(products, terra::ext(example$zoom)),
        file.path(out_dir, paste0("figD1_", variable_name, "_", example_name, "_zoom.tif")),
        zlim = variable$zlim, clip = TRUE
      )
    }
  }
}
