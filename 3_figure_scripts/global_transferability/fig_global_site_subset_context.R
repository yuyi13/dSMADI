#!/usr/bin/env Rscript
# Script: fig_global_site_subset_context.R
# Objective: Plot full-region and 5 km event-year true-colour context for the three global drought sites with flux-tower locations and current analysis footprints.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-08-25
# Last updated: 2026-08-25
# Inputs: Full-region and 5 km Landsat 8/9 RGB composites, normalized site bounds, current marked spatial windows, and main-figure coverage output.
# Outputs: Publication PNG/PDF context figures, a reduced JPEG, and a CSV containing the plotted tower and subset coordinates.
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/global_transferability/fig_global_site_subset_context.R
# Dependencies: R package terra; R base packages graphics, grDevices, utils; Arial font.

options(stringsAsFactors = FALSE)

if (!requireNamespace("terra", quietly = TRUE)) {
  stop("The terra package is required.")
}

SITE_PATH <- file.path(
  "/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/config",
  "sites_normalized.csv"
)
WINDOW_PATH <- file.path(
  "/g/data/ym05/agri_drought/global_transferability/evaluation/modis",
  "drought_story_spatial_windows_marked.csv"
)
MAIN_COVERAGE_PATH <- file.path(
  "/g/data/ym05/agri_drought/global_transferability/evaluation/modis",
  "drought_story_monthly_coverage.csv"
)
TRUE_COLOUR_ROOT <- file.path(
  "/g/data/ym05/agri_drought/global_transferability/reference",
  "true_colour_full_regions"
)
ZOOM_TRUE_COLOUR_ROOT <- file.path(
  "/g/data/ym05/agri_drought/global_transferability/reference",
  "true_colour_marked_windows"
)
FIGURE_ROOT <- "/g/data/ym05/agri_drought/figures/global_transferability"
OUTPUT_BASE <- file.path(
  FIGURE_ROOT,
  "smadi_drought_site_context_true_colour"
)
COORDINATE_PATH <- paste0(OUTPUT_BASE, "_coordinates.csv")

FIGURE_WIDTH_IN   <- 18.0
FIGURE_HEIGHT_IN  <- 12.75
OUTPUT_DPI        <- 400
JPEG_WIDTH_PX     <- 2000L
JPEG_QUALITY      <- 90L
ORDINARY_CEX      <- 2.00
AXIS_CEX          <- 2.40
PANEL_TITLE_CEX   <- 3.00
LEGEND_TEXT_CEX   <- 4.00
LEGEND_SYMBOL_CEX <- 4.80
TOWER_OUTER_CEX   <- 3.50
TOWER_INNER_CEX   <- 2.96
FULL_PANEL_MAR    <- c(2.6, 5.8, 5.0, 1.4)
ZOOM_PANEL_MAR    <- c(5.6, 5.8, 2.8, 1.4)
ZOOM_TITLE_LINE   <- 0.70
LEGEND_SYMBOL_Y   <- 0.65
LATITUDE_NDC_X    <- 0.0125
WINDOW_SIZE_M     <- 5000
INPUT_SCALE       <- 10000
DISPLAY_MIN       <- 0.01
DISPLAY_MAX       <- 0.30
DISPLAY_GAMMA     <- 0.65
TARGET_RES_M      <- 60
COL_WINDOW        <- "#0072B5"
COL_TOWER         <- "#000000"
COL_MISSING       <- "#FFFFFF"

EVENTS <- data.frame(
  site_id = c("US-Mo3", "CH-Oe2", "CN-Dmn"),
  year    = c(2023L, 2022L, 2021L),
  utm_epsg = c(32615L, 32632L, 32647L),
  full_true_colour_file = c(
    "landsat89_true_colour_full_US-Mo3_20230101_20231231.tif",
    "landsat89_true_colour_full_CH-Oe2_20220101_20221231.tif",
    "landsat89_true_colour_full_CN-Dmn_20210101_20211231.tif"
  ),
  zoom_true_colour_file = c(
    "landsat89_true_colour_US-Mo3_20230101_20231231.tif",
    "landsat89_true_colour_CH-Oe2_20220101_20221231.tif",
    "landsat89_true_colour_CN-Dmn_20210101_20211231.tif"
  )
)

assert_file <- function(path) {
  if (!file.exists(path)) {
    stop("Missing required file: ", path)
  }
}

make_lonlat_template <- function(site_row) {
  mid_latitude <- mean(c(site_row$min_lat, site_row$max_lat))
  width_m <- (site_row$max_lon - site_row$min_lon) *
    111320 * cos(mid_latitude * pi / 180)
  height_m <- (site_row$max_lat - site_row$min_lat) * 111320
  terra::rast(
    ncols = max(1L, as.integer(round(width_m / TARGET_RES_M))),
    nrows = max(1L, as.integer(round(height_m / TARGET_RES_M))),
    xmin = site_row$min_lon,
    xmax = site_row$max_lon,
    ymin = site_row$min_lat,
    ymax = site_row$max_lat,
    crs = "EPSG:4326"
  )
}

prepare_full_true_colour <- function(path, site_row) {
  assert_file(path)
  source <- terra::rast(path)
  if (terra::nlyr(source) != 3L) {
    stop("Expected a three-band RGB raster: ", path)
  }
  source <- source / INPUT_SCALE
  terra::project(
    source,
    make_lonlat_template(site_row),
    method = "bilinear"
  )
}

prepare_zoom_true_colour <- function(path) {
  assert_file(path)
  source <- terra::rast(path)
  if (terra::nlyr(source) != 3L) {
    stop("Expected a three-band RGB raster: ", path)
  }
  source
}

true_colour_raster_image <- function(raster) {
  channels <- lapply(
    seq_len(3L),
    function(layer_index) {
      values <- terra::as.matrix(raster[[layer_index]], wide = TRUE)
      display <- pmin(
        pmax(
          (values - DISPLAY_MIN) / (DISPLAY_MAX - DISPLAY_MIN),
          0
        ),
        1
      )
      display^DISPLAY_GAMMA
    }
  )
  missing <- !is.finite(channels[[1]]) |
    !is.finite(channels[[2]]) |
    !is.finite(channels[[3]])
  channels <- lapply(
    channels,
    function(channel) {
      channel[!is.finite(channel)] <- 0
      channel
    }
  )
  colours <- matrix(
    grDevices::rgb(
      channels[[1]],
      channels[[2]],
      channels[[3]],
      maxColorValue = 1
    ),
    nrow = nrow(channels[[1]]),
    ncol = ncol(channels[[1]])
  )
  colours[missing] <- COL_MISSING
  grDevices::as.raster(colours)
}

make_window_polygon <- function(window_row, utm_epsg) {
  if (window_row$utm_epsg != utm_epsg) {
    stop("Selected-window CRS mismatch for ", window_row$site_id)
  }
  half_size <- WINDOW_SIZE_M / 2
  window_utm <- terra::as.polygons(
    terra::ext(
      window_row$centre_easting_m - half_size,
      window_row$centre_easting_m + half_size,
      window_row$centre_northing_m - half_size,
      window_row$centre_northing_m + half_size
    ),
    crs = sprintf("EPSG:%d", utm_epsg)
  )
  terra::project(window_utm, "EPSG:4326")
}

make_tower_point <- function(site_row) {
  terra::vect(
    data.frame(lon = site_row$lon, lat = site_row$lat),
    geom = c("lon", "lat"),
    crs = "EPSG:4326"
  )
}

polygon_xy <- function(polygon) {
  geometry <- terra::geom(polygon)
  geometry[, c("x", "y"), drop = FALSE]
}

draw_window <- function(window_polygon) {
  coordinates <- polygon_xy(window_polygon)
  graphics::polygon(
    coordinates[, "x"],
    coordinates[, "y"],
    border = "#FFFFFF",
    lwd = 5.2
  )
  graphics::polygon(
    coordinates[, "x"],
    coordinates[, "y"],
    border = COL_WINDOW,
    lwd = 2.8
  )
}

draw_tower <- function(tower_point) {
  coordinates <- terra::crds(tower_point)[1, ]
  graphics::points(
    coordinates[[1]],
    coordinates[[2]],
    pch = 24,
    cex = TOWER_OUTER_CEX,
    lwd = 2.8,
    col = "#FFFFFF",
    bg = COL_TOWER
  )
  graphics::points(
    coordinates[[1]],
    coordinates[[2]],
    pch = 24,
    cex = TOWER_INNER_CEX,
    lwd = 0.8,
    col = COL_TOWER,
    bg = COL_TOWER
  )
}

to_ndc_point <- function(x, y) {
  c(
    x = graphics::grconvertX(x, from = "user", to = "ndc"),
    y = graphics::grconvertY(y, from = "user", to = "ndc")
  )
}

draw_full_panel <- function(product, panel_index) {
  site <- product$site
  raster <- product$full_raster
  x_ticks <- seq(site$min_lon, site$max_lon, length.out = 3L)
  y_ticks <- seq(site$min_lat, site$max_lat, length.out = 3L)

  graphics::par(
    family = "Arial",
    mar = FULL_PANEL_MAR,
    mgp = c(4.0, 1.4, 0),
    tcl = -0.35,
    pty = "s",
    xaxs = "i",
    yaxs = "i"
  )
  graphics::plot.new()
  graphics::plot.window(
    xlim = c(site$min_lon, site$max_lon),
    ylim = c(site$min_lat, site$max_lat),
    xaxs = "i",
    yaxs = "i"
  )
  graphics::rasterImage(
    true_colour_raster_image(raster),
    site$min_lon,
    site$min_lat,
    site$max_lon,
    site$max_lat,
    interpolate = FALSE
  )
  draw_window(product$window)
  draw_tower(product$tower)
  graphics::axis(
    1,
    at = x_ticks,
    labels = sprintf("%.1f", x_ticks),
    cex.axis = AXIS_CEX,
    lwd = 1.4,
    lwd.ticks = 1.4
  )
  graphics::axis(
    2,
    at = y_ticks,
    labels = c("", sprintf("%.1f", y_ticks[-1L])),
    las = 2,
    cex.axis = AXIS_CEX,
    lwd = 1.4,
    lwd.ticks = 1.4
  )
  graphics::title(
    main = sprintf(
      "(%s) %s (%d)",
      letters[[panel_index]],
      site$site_id,
      product$event$year
    ),
    line = 1.1,
    cex.main = PANEL_TITLE_CEX,
    font.main = 1
  )
  graphics::box(col = "#222222", lwd = 1.4)

  window_coordinates <- unique(polygon_xy(product$window))
  southern_corners <- window_coordinates[
    order(window_coordinates[, "y"])[seq_len(2L)],
    ,
    drop = FALSE
  ]
  southwest <- southern_corners[
    which.min(southern_corners[, "x"]),
    ,
    drop = FALSE
  ]
  southeast <- southern_corners[
    which.max(southern_corners[, "x"]),
    ,
    drop = FALSE
  ]
  invisible(list(
    left = to_ndc_point(southwest[, "x"], southwest[, "y"]),
    right = to_ndc_point(southeast[, "x"], southeast[, "y"]),
    plot_bottom = to_ndc_point(site$min_lon, site$min_lat),
    plot_top = to_ndc_point(site$min_lon, site$max_lat)
  ))
}

tower_inside_window <- function(product) {
  tower_utm <- terra::project(
    product$tower,
    sprintf("EPSG:%d", product$event$utm_epsg)
  )
  tower_coordinates <- terra::crds(tower_utm)[1, ]
  window <- product$window_row
  half_size <- WINDOW_SIZE_M / 2
  abs(tower_coordinates[[1]] - window$centre_easting_m) <= half_size &&
    abs(tower_coordinates[[2]] - window$centre_northing_m) <= half_size
}

draw_zoom_panel <- function(product, panel_index) {
  raster <- product$zoom_raster
  window <- product$window_row
  half_size <- WINDOW_SIZE_M / 2
  x_limits <- c(
    window$centre_easting_m - half_size,
    window$centre_easting_m + half_size
  )
  y_limits <- c(
    window$centre_northing_m - half_size,
    window$centre_northing_m + half_size
  )
  x_ticks <- seq(x_limits[[1]], x_limits[[2]], length.out = 3L)
  y_ticks <- seq(y_limits[[1]], y_limits[[2]], length.out = 3L)
  longitude_points <- terra::vect(
    data.frame(x = x_ticks, y = rep(y_limits[[1]], length(x_ticks))),
    geom = c("x", "y"),
    crs = terra::crs(raster)
  )
  latitude_points <- terra::vect(
    data.frame(x = rep(x_limits[[1]], length(y_ticks)), y = y_ticks),
    geom = c("x", "y"),
    crs = terra::crs(raster)
  )
  longitude_labels <- terra::crds(
    terra::project(longitude_points, "EPSG:4326")
  )[, "x"]
  latitude_labels <- terra::crds(
    terra::project(latitude_points, "EPSG:4326")
  )[, "y"]

  graphics::par(
    family = "Arial",
    mar = ZOOM_PANEL_MAR,
    mgp = c(4.0, 1.4, 0),
    tcl = -0.35,
    pty = "s",
    xaxs = "i",
    yaxs = "i"
  )
  graphics::plot.new()
  graphics::plot.window(
    xlim = x_limits,
    ylim = y_limits,
    xaxs = "i",
    yaxs = "i"
  )
  graphics::rasterImage(
    true_colour_raster_image(raster),
    x_limits[[1]],
    y_limits[[1]],
    x_limits[[2]],
    y_limits[[2]],
    interpolate = FALSE
  )
  if (tower_inside_window(product)) {
    draw_tower(terra::project(product$tower, terra::crs(raster)))
  }
  graphics::axis(
    1,
    at = x_ticks,
    labels = sprintf("%.2f", longitude_labels),
    cex.axis = AXIS_CEX,
    lwd = 1.4,
    lwd.ticks = 1.4
  )
  graphics::axis(
    2,
    at = y_ticks,
    labels = c("", sprintf("%.2f", latitude_labels[-1L])),
    las = 2,
    cex.axis = AXIS_CEX,
    lwd = 1.4,
    lwd.ticks = 1.4
  )
  graphics::mtext(
    "Longitude (°E)",
    side = 1,
    line = 4.1,
    cex = ORDINARY_CEX
  )
  graphics::title(
    main = sprintf(
      "(%s) %s (5 × 5 km)",
      letters[[panel_index]],
      product$site$site_id
    ),
    line = ZOOM_TITLE_LINE,
    cex.main = PANEL_TITLE_CEX,
    font.main = 1
  )
  graphics::box(col = "#222222", lwd = 1.4)
  invisible(list(
    left = to_ndc_point(x_limits[[1]], y_limits[[2]]),
    right = to_ndc_point(x_limits[[2]], y_limits[[2]]),
    plot_bottom = to_ndc_point(x_limits[[1]], y_limits[[1]]),
    plot_top = to_ndc_point(x_limits[[1]], y_limits[[2]])
  ))
}

draw_figure_overlay <- function(full_connectors, zoom_connectors) {
  graphics::par(
    family = "Arial",
    cex = 1,
    fig = c(0, 1, 0, 1),
    mar = c(0, 0, 0, 0),
    new = TRUE,
    xpd = NA
  )
  graphics::plot.new()
  graphics::plot.window(
    xlim = c(0, 1),
    ylim = c(0, 1),
    xaxs = "i",
    yaxs = "i"
  )
  for (site_index in seq_along(full_connectors)) {
    for (side in c("left", "right")) {
      start_ndc <- full_connectors[[site_index]][[side]]
      end_ndc <- zoom_connectors[[site_index]][[side]]
      start <- c(
        x = graphics::grconvertX(start_ndc[["x"]], from = "ndc", to = "user"),
        y = graphics::grconvertY(start_ndc[["y"]], from = "ndc", to = "user")
      )
      end <- c(
        x = graphics::grconvertX(end_ndc[["x"]], from = "ndc", to = "user"),
        y = graphics::grconvertY(end_ndc[["y"]], from = "ndc", to = "user")
      )
      graphics::segments(
        start[["x"]],
        start[["y"]],
        end[["x"]],
        end[["y"]],
        col = "#FFFFFF",
        lwd = 4.2,
        lty = 1
      )
      graphics::segments(
        start[["x"]],
        start[["y"]],
        end[["x"]],
        end[["y"]],
        col = COL_WINDOW,
        lwd = 1.8,
        lty = 2
      )
    }
  }
  full_mid_y <- mean(c(
    full_connectors[[1L]]$plot_bottom[["y"]],
    full_connectors[[1L]]$plot_top[["y"]]
  ))
  zoom_mid_y <- mean(c(
    zoom_connectors[[1L]]$plot_bottom[["y"]],
    zoom_connectors[[1L]]$plot_top[["y"]]
  ))
  latitude_x <- graphics::grconvertX(
    LATITUDE_NDC_X,
    from = "ndc",
    to = "user"
  )
  latitude_y <- vapply(
    c(full_mid_y, zoom_mid_y),
    graphics::grconvertY,
    numeric(1L),
    from = "ndc",
    to = "user"
  )
  graphics::text(
    x = latitude_x,
    y = latitude_y,
    labels = rep("Latitude (°N)", 2L),
    srt = 90,
    cex = ORDINARY_CEX,
    family = "Arial"
  )
  invisible(NULL)
}

draw_legend <- function() {
  graphics::par(
    family = "Arial",
    mar = c(0, 0, 0, 0),
    pty = "m"
  )
  graphics::plot.new()
  graphics::plot.window(
    xlim = c(0, 1),
    ylim = c(0, 1),
    xaxs = "i",
    yaxs = "i"
  )

  tower_x <- 0.25
  subset_x <- 0.52
  symbol_y <- LEGEND_SYMBOL_Y
  graphics::points(
    tower_x,
    symbol_y,
    pch = 24,
    cex = LEGEND_SYMBOL_CEX,
    lwd = 1.8,
    col = COL_TOWER,
    bg = COL_TOWER
  )
  graphics::text(
    tower_x + 0.054,
    symbol_y,
    labels = "Flux tower",
    adj = c(0, 0.5),
    cex = LEGEND_TEXT_CEX
  )
  graphics::rect(
    subset_x - 0.020,
    symbol_y - 0.170,
    subset_x + 0.020,
    symbol_y + 0.170,
    border = COL_WINDOW,
    lwd = 4.8
  )
  graphics::text(
    subset_x + 0.054,
    symbol_y,
    labels = "Selected 5 × 5 km subset",
    adj = c(0, 0.5),
    cex = LEGEND_TEXT_CEX
  )
  invisible(NULL)
}

coordinate_row <- function(product) {
  site <- product$site
  window <- product$window_row
  coordinates <- polygon_xy(product$window)
  unique_coordinates <- unique(coordinates)
  if (nrow(unique_coordinates) != 4L) {
    stop("Expected four unique selected-window corners for ", site$site_id)
  }
  southwest <- unique_coordinates[
    which.min(unique_coordinates[, "x"] + unique_coordinates[, "y"]),
    ,
    drop = FALSE
  ]
  northeast <- unique_coordinates[
    which.max(unique_coordinates[, "x"] + unique_coordinates[, "y"]),
    ,
    drop = FALSE
  ]
  northwest <- unique_coordinates[
    which.min(unique_coordinates[, "x"] - unique_coordinates[, "y"]),
    ,
    drop = FALSE
  ]
  southeast <- unique_coordinates[
    which.max(unique_coordinates[, "x"] - unique_coordinates[, "y"]),
    ,
    drop = FALSE
  ]
  data.frame(
    site_id = site$site_id,
    event_year = product$event$year,
    tower_lon = site$lon,
    tower_lat = site$lat,
    full_min_lon = site$min_lon,
    full_min_lat = site$min_lat,
    full_max_lon = site$max_lon,
    full_max_lat = site$max_lat,
    subset_utm_epsg = window$utm_epsg,
    subset_centre_easting_m = window$centre_easting_m,
    subset_centre_northing_m = window$centre_northing_m,
    subset_sw_lon = southwest[, "x"],
    subset_sw_lat = southwest[, "y"],
    subset_nw_lon = northwest[, "x"],
    subset_nw_lat = northwest[, "y"],
    subset_ne_lon = northeast[, "x"],
    subset_ne_lat = northeast[, "y"],
    subset_se_lon = southeast[, "x"],
    subset_se_lat = southeast[, "y"],
    subset_size_m = WINDOW_SIZE_M,
    source_full_true_colour = product$full_path,
    source_zoom_true_colour = product$zoom_path
  )
}

validate_windows_against_main_figure <- function(window_table) {
  assert_file(MAIN_COVERAGE_PATH)
  coverage <- utils::read.csv(MAIN_COVERAGE_PATH, stringsAsFactors = FALSE)
  required_columns <- c(
    "site_id",
    "offset_easting_m",
    "offset_northing_m"
  )
  if (!all(required_columns %in% names(coverage))) {
    stop("Main-figure coverage table lacks the expected window-offset columns.")
  }
  main_windows <- unique(coverage[, required_columns, drop = FALSE])
  for (site_id in EVENTS$site_id) {
    marked <- window_table[window_table$site_id == site_id, , drop = FALSE]
    current <- main_windows[main_windows$site_id == site_id, , drop = FALSE]
    if (nrow(marked) != 1L || nrow(current) != 1L) {
      stop("Could not resolve one marked and one main-figure window for ", site_id)
    }
    offsets_match <- isTRUE(all.equal(
      c(marked$offset_easting_m, marked$offset_northing_m),
      c(current$offset_easting_m, current$offset_northing_m),
      tolerance = 1e-8
    ))
    if (!offsets_match) {
      stop(
        "Marked window does not match the current main-figure offsets for ",
        site_id
      )
    }
  }
  invisible(TRUE)
}

prepare_products <- function() {
  assert_file(SITE_PATH)
  assert_file(WINDOW_PATH)
  site_table <- utils::read.csv(SITE_PATH, stringsAsFactors = FALSE)
  window_table <- utils::read.csv(WINDOW_PATH, stringsAsFactors = FALSE)
  validate_windows_against_main_figure(window_table)
  products <- vector("list", nrow(EVENTS))

  for (event_index in seq_len(nrow(EVENTS))) {
    event <- EVENTS[event_index, , drop = FALSE]
    site <- site_table[
      site_table$site_id == event$site_id,
      ,
      drop = FALSE
    ]
    window <- window_table[
      window_table$site_id == event$site_id,
      ,
      drop = FALSE
    ]
    if (nrow(site) != 1L || nrow(window) != 1L) {
      stop("Expected one site and one selected window for ", event$site_id)
    }
    full_path <- file.path(
      TRUE_COLOUR_ROOT,
      event$full_true_colour_file
    )
    zoom_path <- file.path(
      ZOOM_TRUE_COLOUR_ROOT,
      event$zoom_true_colour_file
    )
    window_polygon <- make_window_polygon(window, event$utm_epsg)
    products[[event_index]] <- list(
      event = event,
      site = site,
      window_row = window,
      full_raster = prepare_full_true_colour(full_path, site),
      zoom_raster = prepare_zoom_true_colour(zoom_path),
      window = window_polygon,
      tower = make_tower_point(site),
      full_path = full_path,
      zoom_path = zoom_path
    )
  }
  products
}

plot_figure <- function(products) {
  graphics::layout(
    matrix(
      c(1, 2, 3, 4, 5, 6, 7, 7, 7),
      nrow = 3L,
      byrow = TRUE
    ),
    widths = rep(1, 3),
    heights = c(1, 1, 0.20)
  )
  graphics::par(oma = c(0.2, 5.0, 0.2, 2.8))
  full_connectors <- vector("list", length(products))
  zoom_connectors <- vector("list", length(products))
  for (panel_index in seq_along(products)) {
    full_connectors[[panel_index]] <- draw_full_panel(
      products[[panel_index]],
      panel_index
    )
  }
  for (panel_index in seq_along(products)) {
    zoom_connectors[[panel_index]] <- draw_zoom_panel(
      products[[panel_index]],
      panel_index + length(products)
    )
  }
  draw_legend()
  draw_figure_overlay(full_connectors, zoom_connectors)
  invisible(NULL)
}

render_figure <- function(products) {
  dir.create(FIGURE_ROOT, recursive = TRUE, showWarnings = FALSE)
  png_path <- paste0(OUTPUT_BASE, ".png")
  pdf_path <- paste0(OUTPUT_BASE, ".pdf")
  jpeg_path <- paste0(OUTPUT_BASE, ".jpg")
  jpeg_height_px <- as.integer(round(
    JPEG_WIDTH_PX * FIGURE_HEIGHT_IN / FIGURE_WIDTH_IN
  ))
  jpeg_res <- JPEG_WIDTH_PX / FIGURE_WIDTH_IN

  grDevices::png(
    png_path,
    width = FIGURE_WIDTH_IN,
    height = FIGURE_HEIGHT_IN,
    units = "in",
    res = OUTPUT_DPI,
    type = "cairo-png",
    bg = "white",
    pointsize = 10
  )
  plot_figure(products)
  grDevices::dev.off()

  grDevices::cairo_pdf(
    pdf_path,
    width = FIGURE_WIDTH_IN,
    height = FIGURE_HEIGHT_IN,
    family = "Arial",
    pointsize = 10,
    bg = "white"
  )
  plot_figure(products)
  grDevices::dev.off()

  grDevices::jpeg(
    jpeg_path,
    width = JPEG_WIDTH_PX,
    height = jpeg_height_px,
    units = "px",
    res = jpeg_res,
    quality = JPEG_QUALITY,
    type = "cairo",
    bg = "white",
    pointsize = 10
  )
  plot_figure(products)
  grDevices::dev.off()

  coordinate_table <- do.call(rbind, lapply(products, coordinate_row))
  utils::write.csv(coordinate_table, COORDINATE_PATH, row.names = FALSE)
  message("Wrote: ", png_path)
  message("Wrote: ", pdf_path)
  message("Wrote: ", jpeg_path)
  message("Wrote: ", COORDINATE_PATH)
}

products <- prepare_products()
render_figure(products)
