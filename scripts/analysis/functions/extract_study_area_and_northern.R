#!/usr/bin/env Rscript
# Script: extract_study_area_and_northern.R
# Objective: Extract the source data of Figs. 1, 17, 18, A1 and B1 (study area, footprint illustration, northern sites, 10:00 land surface temperature).
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-22
# Last updated: 2026-12-22
# Inputs: <store>/ (site tables, WorldCover tiles, climate zones, true-colour composites, weekly tables, 10:00 LST, daily dSMADI maps, tower fluxes), <layers>/ (WorldCover, Australian outline); DSMADI_SENTINEL2_FILE for Fig. 17 and DSMADI_HIMAWARI_ROOT for Fig. B1.
# Outputs: fig01_*, fig17_*, fig18_*, figA1_* and figB1_* in the output folder.
# Usage: sourced by scripts/analysis/step9.1_extract_figure_source_data.R, for example with the arguments fig01 fig18 figA1
# Dependencies: R package terra, stats, utils; extraction_helpers.R

# Two inputs are not part of the processing store, so their places are given by
# environment variables:
# - DSMADI_SENTINEL2_FILE: GeoTIFF with the bands B4, B3 and B2 (surface
#   reflectance times 10,000, 10 m, EPSG:32755) of the Sentinel-2 scene of
#   24 December 2024 around the Narrabri flux tower, as downloaded from
#   Google Earth Engine (COPERNICUS/S2_SR_HARMONIZED);
# - DSMADI_HIMAWARI_ROOT: folder of the Himawari-8 LST collection
#   (doi:10.25901/1hww-x877) with the sub-folders year/month/day.

# Sites, years and UTM zones of the three northern drought events, in the
# order of the figures.
FIG18_EVENTS <- data.frame(
  site_id  = c("US-Mo3", "CH-Oe2", "CN-Dmn"),
  year     = c(2023L, 2022L, 2021L),
  utm_epsg = c(32615L, 32632L, 32647L)
)

# Side length of the event windows and cell size of the dSMADI maps, in metres.
FIG18_WINDOW_M <- 5000
FIG18_CELL_M   <- 100

# Fig. A1 shows each 1 x 1 degree region on 544 x 544 pixels, so one cell per
# pixel is kept.
FIGA1_REGION_CELLS <- 544

# ----------------------------------------------------------------------------
# Fig. 1: study area
# ----------------------------------------------------------------------------

# Take the cells that raster::image() drew in the published maps: a regular
# sample of at most maxcell cells, whose rows and columns sit at the centres
# of equal steps. The terra sample of display_sample() falls on other cells
# and gives a visibly different pattern.
fig01_display_sample <- function(layer, maxcell = 500000) {
  step      <- sqrt(terra::ncell(layer) / maxcell)
  n_rows    <- floor(nrow(layer) / step)
  n_columns <- floor(ncol(layer) / step)
  rows      <- round((seq_len(n_rows) - 0.5) * nrow(layer) / n_rows)
  columns   <- round((seq_len(n_columns) - 0.5) * ncol(layer) / n_columns)

  sampled <- terra::rast(
    terra::as.matrix(layer, wide = TRUE)[rows, columns],
    extent = terra::ext(layer),
    crs    = "EPSG:4326"
  )
  names(sampled) <- names(layer)
  sampled
}

# Read the northern site table of the processing store in the figure order.
fig01_northern_sites <- function(data_root) {
  sites <- utils::read.csv(
    file.path(data_root, "agri_drought", "code", "global", "config", "sites_normalized.csv"),
    stringsAsFactors = FALSE
  )
  sites[match(FIG18_EVENTS$site_id, sites$site_id), ]
}

# Join the 12 Australian and the three northern sites into one table, in the
# order of the panels (a) to (o).
fig01_site_table <- function(data_root) {
  australian <- utils::read.csv(
    file.path(data_root, "agri_drought", "code", "analytic_scripts", "0_study_sites.csv"),
    stringsAsFactors = FALSE
  )
  northern <- fig01_northern_sites(data_root)

  sites <- data.frame(
    site_id = c(paste0("AU-", australian$siteid), northern$site_id),
    lon     = c(australian$lon, northern$lon),
    lat     = c(australian$lat, northern$lat),
    min_lon = c(australian$xmn, northern$min_lon),
    max_lon = c(australian$xmx, northern$max_lon),
    min_lat = c(australian$ymn, northern$min_lat),
    max_lat = c(australian$ymx, northern$max_lat)
  )
  data.frame(panel = letters[seq_len(nrow(sites))], sites)
}

# Read one 1 x 1 degree land-cover tile at 0.001 degrees as a matrix of
# classes: the Australian tiles are cut from the continental layer, the
# northern ones have their own files.
fig01_tile_matrix <- function(site, worldcover, northern_dir) {
  if (startsWith(site$site_id, "AU-")) {
    tile <- terra::crop(worldcover, terra::ext(site$min_lon, site$max_lon, site$min_lat, site$max_lat))
  } else {
    tile <- terra::rast(file.path(northern_dir, paste0("worldcover_v200_2021_", site$site_id, "_0p001.tif")))
  }

  if (nrow(tile) != 1000 || ncol(tile) != 1000) {
    stop("Expected 1000 x 1000 cells for the tile ", site$site_id)
  }
  terra::as.matrix(tile, wide = TRUE)
}

extract_fig01 <- function(data_root, layers_root, out_dir) {
  reference_dir  <- file.path(data_root, "agri_drought", "global_transferability", "reference")
  worldcover_dir <- file.path(layers_root, "EO_collections", "ESA", "WorldCover")

  sites <- fig01_site_table(data_root)
  write_table(sites, file.path(out_dir, "fig01_sites.csv"))

  # Map A: WorldCover classes at 0.01 degrees inside the Australian outline,
  # without the class of permanent water bodies (80), then the drawn cells.
  outline    <- terra::vect(file.path(layers_root, "aus_bounds", "aus_adm", "AUS_adm0.shp"))
  land_cover <- terra::mask(terra::rast(file.path(worldcover_dir, "ESA_WorldCover_1km_v200.tif")), outline)
  land_cover <- terra::classify(land_cover, cbind(80, NA))
  land_cover <- fig01_display_sample(land_cover)
  names(land_cover) <- "land_cover"
  write_byte_tif(land_cover, file.path(out_dir, "fig01_australia_land_cover.tif"))

  # Panels (a) to (o): all cells of the 15 tiles as one stack. The tiles lie
  # in different places, so the stack uses the relative position inside the
  # tile (0 to 1); the bounds are in fig01_sites.csv.
  worldcover <- terra::rast(file.path(worldcover_dir, "ESA_WorldCover_100m_v200.tif"))
  tiles      <- lapply(seq_len(nrow(sites)), function(k) {
    terra::rast(
      fig01_tile_matrix(sites[k, ], worldcover, file.path(reference_dir, "esa_worldcover_2021")),
      extent = terra::ext(0, 1, 0, 1)
    )
  })
  tiles        <- terra::rast(tiles)
  names(tiles) <- sites$site_id
  write_byte_tif(tiles, file.path(out_dir, "fig01_tile_land_cover.tif"))

  # Map B: Koeppen-Geiger zones of 1991-2020 between 60 degrees south and
  # 85 degrees north, in the Robinson projection at 20 km as drawn.
  display_extent <- terra::ext(-180, 180, -60, 85)
  zones          <- terra::rast(file.path(reference_dir, "koppen_geiger", "1991_2020", "koppen_geiger_0p1.tif"))
  zones          <- terra::project(
    terra::crop(zones, display_extent),
    "ESRI:54030",
    method = "near",
    res    = 20000,
    mask   = TRUE
  )
  terra::coltab(zones) <- NULL
  names(zones)         <- "climate_zone"
  write_byte_tif(zones, file.path(out_dir, "fig01_climate_zones.tif"))

  # Coastline of map B: the dissolved countries of Natural Earth (1:110
  # million, public domain).
  land <- terra::makeValid(terra::vect(file.path(reference_dir, "natural_earth", "ne_110m_admin_0_countries.shp")))
  land <- terra::crop(terra::aggregate(land), display_extent)
  terra::values(land) <- data.frame(name = "Land")
  land_path <- file.path(out_dir, "fig01_world_land.geojson")
  terra::writeVector(land, land_path, filetype = "GeoJSON", overwrite = TRUE, options = "COORDINATE_PRECISION=3")
  report_file(land_path)
}

# ----------------------------------------------------------------------------
# Fig. 17: footprint illustration
# ----------------------------------------------------------------------------

# Blend two images as the Python Imaging Library does: the result is cut to
# whole levels and kept between 0 and 255. A weight above 1 strengthens the
# difference between image and base.
fig17_blend <- function(base, image, weight) {
  pmin(pmax(trunc(base + weight * (image - base)), 0), 255)
}

# Grey level of each cell, with the integer weights of the same library.
fig17_grey <- function(levels) {
  (levels[, 1] * 19595 + levels[, 2] * 38470 + levels[, 3] * 7471 + 32768) %/% 65536
}

extract_fig17 <- function(data_root, layers_root, out_dir) {
  scene_path <- Sys.getenv("DSMADI_SENTINEL2_FILE")
  if (!file.exists(scene_path)) {
    message("Skipped: set DSMADI_SENTINEL2_FILE to the Sentinel-2 crop (see the top of this file).")
    return(invisible(NULL))
  }

  # Natural-colour stretch of the original illustration, then its small gains
  # in colour, brightness and contrast.
  scene  <- terra::rast(scene_path)
  levels <- trunc(pmin(pmax((terra::values(scene) - 150) / 3050, 0), 1)^(1 / 1.15) * 255)
  levels <- fig17_blend(fig17_grey(levels), levels, 1.08)
  levels <- fig17_blend(0, levels, 1.05)
  levels <- fig17_blend(trunc(mean(fig17_grey(levels)) + 0.5), levels, 1.05)

  # The background is faded by 30% white, so that the grids stand out.
  background                <- terra::rast(scene)
  terra::values(background) <- fig17_blend(levels, 255, 0.30)
  names(background)         <- c("red", "green", "blue")
  fig18_write_levels(background, file.path(out_dir, "fig17_sentinel2_background.tif"))
}

# ----------------------------------------------------------------------------
# Fig. 18: drought propagation at the northern sites
# ----------------------------------------------------------------------------

# Median of the finite values, or NA when there is none.
fig18_finite_median <- function(values) {
  values <- values[is.finite(values)]
  if (length(values) == 0) {
    return(NA_real_)
  }
  stats::median(values)
}

# Weekly medians of the daily tower evaporation (AET and PET, mm per day).
# Weeks start on Monday, as in the weekly SMADI table.
fig18_weekly_evaporation <- function(file_path) {
  daily <- utils::read.csv(file_path, stringsAsFactors = FALSE)
  daily <- daily[daily$source == "fluxnet" & daily$site_id %in% FIG18_EVENTS$site_id & daily$window_days == 1, ]
  dates <- as.Date(daily$date)

  weekly <- stats::aggregate(
    daily[, c("aet_mm", "pet_mm")],
    by  = list(site_id = daily$site_id, week = dates - (as.integer(format(dates, "%u")) - 1)),
    FUN = fig18_finite_median
  )
  names(weekly) <- c("site_id", "week", "aet_mm_day", "pet_mm_day")
  weekly
}

# Read the 5 x 5 km event windows of the three sites, in the figure order.
fig18_event_windows <- function(data_root) {
  windows <- utils::read.csv(
    file.path(data_root, "agri_drought", "global_transferability", "evaluation", "modis", "drought_story_spatial_windows_marked.csv"),
    stringsAsFactors = FALSE
  )
  windows <- windows[match(FIG18_EVENTS$site_id, windows$site_id), ]
  if (!identical(windows$utm_epsg, FIG18_EVENTS$utm_epsg)) {
    stop("The event windows use other UTM zones than expected.")
  }
  windows
}

# Empty 100 m grid of one event window in UTM coordinates.
fig18_window_grid <- function(window) {
  half <- FIG18_WINDOW_M / 2
  terra::rast(
    xmin       = window$centre_easting_m - half,
    xmax       = window$centre_easting_m + half,
    ymin       = window$centre_northing_m - half,
    ymax       = window$centre_northing_m + half,
    resolution = FIG18_CELL_M,
    crs        = paste0("EPSG:", window$utm_epsg)
  )
}

# Monthly medians of the daily dSMADI maps of one site and year on the grid of
# the event window. Each daily map is first projected with bilinear weights.
fig18_monthly_medians <- function(index_dir, grid, year) {
  months <- format(seq(as.Date(paste0(year, "-01-01")), by = "1 month", length.out = 12), "%Y-%m")
  files  <- sort(list.files(file.path(index_dir, year), pattern = "\\.tif$", full.names = TRUE))
  stamps <- sub("^.*_([0-9]{4})([0-9]{2})[0-9]{2}\\.tif$", "\\1-\\2", basename(files))

  medians <- lapply(months, function(month) {
    daily <- terra::project(terra::rast(files[stamps == month]), grid, method = "bilinear")
    terra::app(daily, fun = fig18_finite_median)
  })
  medians        <- terra::rast(medians)
  names(medians) <- months
  medians
}

# Turn reflectance into the display levels 0 to 255: linear stretch between
# two reflectances, gamma, and the rounding of grDevices::rgb(). Cells without
# a value in any band become white (255), as in the figures.
fig18_display_levels <- function(layers, minimum, maximum, gamma) {
  reflectance <- terra::values(layers)
  missing     <- !stats::complete.cases(reflectance)
  stretched   <- pmin(pmax((reflectance - minimum) / (maximum - minimum), 0), 1)
  levels      <- floor(255 * stretched^gamma + 0.5)
  levels[missing, ] <- 255
  if (any(missing)) {
    message("  ", sum(missing), " cells without data are stored as white")
  }

  display                <- terra::rast(layers)
  terra::values(display) <- levels
  names(display)         <- c("red", "green", "blue")
  display
}

# Write display levels as bytes. All 256 levels are in use, so the file has no
# value for missing cells.
fig18_write_levels <- function(levels, file_path) {
  terra::writeRaster(
    levels,
    filename  = file_path,
    datatype  = "INT1U",
    NAflag    = NA,
    gdal      = GEOTIFF_OPTIONS,
    overwrite = TRUE
  )
  if (!all(terra::values(terra::rast(file_path)) == terra::values(levels))) {
    stop("Stored levels differ from the intended levels in ", file_path)
  }
  report_file(file_path)
}

extract_fig18 <- function(data_root, layers_root, out_dir) {
  store_dir    <- file.path(data_root, "agri_drought", "global_transferability")
  northern_dir <- file.path(data_root, "agri_drought_from_os22")

  # Weekly series with the evaporation columns joined by site and week. The
  # tower SMADI keeps its original values, because the printed correlations
  # use them; the figure script limits them to 0 to 1 for drawing only.
  weekly      <- utils::read.csv(file.path(store_dir, "evaluation", "modis", "weekly_matched.csv"), stringsAsFactors = FALSE)
  weekly$week <- as.Date(weekly$week)
  evaporation <- fig18_weekly_evaporation(
    file.path(northern_dir, "flux_esi_pipeline", "outputs_global_fluxnet", "tower_window_flux_esi.csv")
  )
  weekly <- merge(weekly, evaporation, by = c("site_id", "week"), all.x = TRUE)
  weekly <- weekly[weekly$week >= as.Date("2016-01-01") & weekly$week <= as.Date("2023-12-31"), ]
  weekly <- weekly[order(match(weekly$site_id, FIG18_EVENTS$site_id), weekly$week), ]
  write_table(
    weekly[, c("site_id", "week", "tower_smadi", "moderate_smadi", "highres_smadi", "aet_mm_day", "pet_mm_day")],
    file.path(out_dir, "fig18_weekly_series.csv"),
    digits = c(tower_smadi = 6, moderate_smadi = 6, highres_smadi = 6, aet_mm_day = 6, pet_mm_day = 6)
  )

  # Maps of the event year: 12 monthly dSMADI medians with the 100 colour
  # classes of the figure, and the Landsat 8/9 true-colour composite.
  windows <- fig18_event_windows(data_root)
  for (k in seq_len(nrow(FIG18_EVENTS))) {
    site_id <- FIG18_EVENTS$site_id[k]
    year    <- FIG18_EVENTS$year[k]
    grid    <- fig18_window_grid(windows[k, ])

    medians <- fig18_monthly_medians(
      file.path(northern_dir, "global", "indices", "highres", "gapfilled", "modis", site_id, "smadi_log"),
      grid,
      year
    )
    write_coded_tif(
      medians,
      file.path(out_dir, paste0("fig18_monthly_dsmadi_", site_id, ".tif")),
      zlim      = c(0, 1),
      n_colours = 100,
      n_steps   = 2,
      clip      = TRUE
    )

    scene <- terra::rast(file.path(
      store_dir, "reference", "true_colour_marked_windows",
      paste0("landsat89_true_colour_", site_id, "_", year, "0101_", year, "1231.tif")
    ))
    scene <- terra::crop(scene, terra::ext(grid))
    fig18_write_levels(
      fig18_display_levels(scene, minimum = 0.02, maximum = 0.30, gamma = 0.80),
      file.path(out_dir, paste0("fig18_true_colour_", site_id, ".tif"))
    )
  }
}

# ----------------------------------------------------------------------------
# Fig. A1: true-colour context of the northern sites
# ----------------------------------------------------------------------------

# Longitude-latitude grid of about 60 m that covers one 1 x 1 degree region.
figA1_region_grid <- function(site) {
  width_m  <- (site$max_lon - site$min_lon) * 111320 * cos(mean(c(site$min_lat, site$max_lat)) * pi / 180)
  height_m <- (site$max_lat - site$min_lat) * 111320
  terra::rast(
    ncols = round(width_m / 60),
    nrows = round(height_m / 60),
    xmin  = site$min_lon,
    xmax  = site$max_lon,
    ymin  = site$min_lat,
    ymax  = site$max_lat,
    crs   = "EPSG:4326"
  )
}

# Keep the cells below the centres of the figure pixels, so that the drawing
# shows the same cells as with the full grid.
figA1_pixel_sample <- function(layers, n_cells) {
  rows    <- floor((seq_len(n_cells) - 0.5) / n_cells * nrow(layers)) + 1
  columns <- floor((seq_len(n_cells) - 0.5) / n_cells * ncol(layers)) + 1
  sampled <- lapply(seq_len(terra::nlyr(layers)), function(k) {
    terra::rast(
      terra::as.matrix(layers[[k]], wide = TRUE)[rows, columns],
      extent = terra::ext(layers),
      crs    = terra::crs(layers)
    )
  })
  sampled        <- terra::rast(sampled)
  names(sampled) <- names(layers)
  sampled
}

extract_figA1 <- function(data_root, layers_root, out_dir) {
  reference_dir <- file.path(data_root, "agri_drought", "global_transferability", "reference")
  sites         <- fig01_northern_sites(data_root)
  windows       <- fig18_event_windows(data_root)

  write_table(
    data.frame(
      site_id           = sites$site_id,
      year              = FIG18_EVENTS$year,
      tower_lon         = sites$lon,
      tower_lat         = sites$lat,
      min_lon           = sites$min_lon,
      max_lon           = sites$max_lon,
      min_lat           = sites$min_lat,
      max_lat           = sites$max_lat,
      utm_epsg          = windows$utm_epsg,
      window_easting_m  = windows$centre_easting_m,
      window_northing_m = windows$centre_northing_m
    ),
    file.path(out_dir, "figA1_sites.csv"),
    digits = c(window_easting_m = 2, window_northing_m = 2)
  )

  for (k in seq_len(nrow(FIG18_EVENTS))) {
    site_id   <- FIG18_EVENTS$site_id[k]
    file_stem <- paste0(site_id, "_", FIG18_EVENTS$year[k], "0101_", FIG18_EVENTS$year[k], "1231.tif")

    # Region: reflectance times 10,000 at 60 m in UTM, moved to the
    # longitude-latitude grid and sampled at the pixels of the figure.
    region <- terra::rast(file.path(reference_dir, "true_colour_full_regions", paste0("landsat89_true_colour_full_", file_stem)))
    region <- terra::project(region / 10000, figA1_region_grid(sites[k, ]), method = "bilinear")
    region <- figA1_pixel_sample(region, FIGA1_REGION_CELLS)
    fig18_write_levels(
      fig18_display_levels(region, minimum = 0.01, maximum = 0.30, gamma = 0.65),
      file.path(out_dir, paste0("figA1_region_true_colour_", site_id, ".tif"))
    )

    # Subset: all 30 m cells of the 5 x 5 km window.
    subset <- terra::rast(file.path(reference_dir, "true_colour_marked_windows", paste0("landsat89_true_colour_", file_stem)))
    fig18_write_levels(
      fig18_display_levels(subset, minimum = 0.01, maximum = 0.30, gamma = 0.65),
      file.path(out_dir, paste0("figA1_subset_true_colour_", site_id, ".tif"))
    )
  }
}

# ----------------------------------------------------------------------------
# Fig. B1: land surface temperature at 00:00 UTC and 10:00 local solar time
# ----------------------------------------------------------------------------

extract_figB1 <- function(data_root, layers_root, out_dir) {
  scene_path <- file.path(
    Sys.getenv("DSMADI_HIMAWARI_ROOT"), "2016", "02", "06",
    "20160206T0000-0050_AHI_ANU_LSTv1.4.1_AusSubset_CloudMasked.nc"
  )
  if (!file.exists(scene_path)) {
    message("Skipped: set DSMADI_HIMAWARI_ROOT to the Himawari-8 LST collection (see the top of this file).")
    return(invisible(NULL))
  }

  # First layer of the scene (00:00 UTC) and the composite of the 10-minute
  # scenes that fall on 10:00 local solar time, both of 6 February 2016.
  utc_layer   <- terra::rast(scene_path)[[1]]
  local_layer <- terra::rast(file.path(
    data_root, "agri_drought", "1_himawari_lst_10am_local",
    "20160206_AHI_ANU_LSTv1.4.1_10am_local_mosaiced.tif"
  ))

  layers        <- c(fig01_display_sample(utc_layer), fig01_display_sample(local_layer))
  names(layers) <- c("lst_0000_utc", "lst_1000_local")
  write_coded_tif(
    layers,
    file.path(out_dir, "figB1_lst_maps.tif"),
    zlim      = c(270, 330),
    n_colours = 64,
    n_steps   = 3,
    clip      = TRUE
  )
}
