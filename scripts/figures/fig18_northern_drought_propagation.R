#!/usr/bin/env Rscript
# Script: fig_global_smadi_drought_propagation.R
# Objective: Plot global-site SMADI against FLUXNET SMADI with monthly 100 m drought chips and true-colour context.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-08-19
# Last updated: 2026-08-25
# Inputs: MODIS evaluation weekly_matched.csv, flux-pipeline daily AET/PET table, selected spatial-window CSV, normalized site coordinates, daily high-resolution SMADI GeoTIFFs, event-period Landsat 8/9 RGB GeoTIFFs, and optional SMADI_WINDOW_PATH/SMADI_TRUE_COLOUR_ROOT/SMADI_OUTPUT_SUFFIX/SMADI_LEGEND_ONLY environment overrides.
# Outputs: PNG/PDF three-panel drought figure, standalone legend, monthly spatial-coverage CSV, and weekly AET/PET plotting table; alternate outputs receive SMADI_OUTPUT_SUFFIX when set.
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/global_transferability/fig_global_smadi_drought_propagation.R; or SMADI_LEGEND_ONLY=1 Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/global_transferability/fig_global_smadi_drought_propagation.R
# Dependencies: R packages ggsci, pals, terra; R base packages graphics, grDevices, stats, utils; Arial font

options(stringsAsFactors = FALSE)

if (!requireNamespace("terra", quietly = TRUE)) {
  stop("The terra package is required.")
}
if (!requireNamespace("ggsci", quietly = TRUE)) {
  stop("The ggsci package is required.")
}
if (!requireNamespace("pals", quietly = TRUE)) {
  stop("The pals package is required.")
}

NDVI_SOURCE          <- "modis"
PLOT_START           <- as.Date("2016-01-01")
PLOT_END             <- as.Date("2023-12-31")
AET_PET_MAX          <- 8
AET_PET_TICKS        <- seq(0, AET_PET_MAX, by = 2)
CHIP_SIZE_M          <- 5000
CHIP_RES_M           <- 100
FIGURE_WIDTH_IN      <- 24
FIGURE_HEIGHT_IN     <- 24
LEGEND_HEIGHT_IN     <- 3
OUTPUT_DPI           <- 300
FONT_SCALE           <- 2.5
SPATIAL_MONTHS       <- 12L
SPATIAL_COLUMNS      <- 14L
TRUE_COLOUR_GAP      <- 0.16
PANEL_TITLE_CEX      <- 1.76 * FONT_SCALE
TIME_LEGEND_CEX      <- 3.20
AXIS_LABEL_CEX       <- 3.20
Y_AXIS_TITLE_CEX     <- 2.40
LEGEND_SYMBOL_CEX    <- 3.00
TIME_POINT_CEX       <- 1.30
MONTH_LABEL_CEX      <- 3.20
TRUE_COLOUR_MIN      <- 0.02
TRUE_COLOUR_MAX      <- 0.30
TRUE_COLOUR_GAMMA    <- 0.80
PAIR_SPACER_HEIGHT   <- 0.18
TIME_SPATIAL_GAP     <- 0.027
TIME_ROW_HEIGHT      <- 1.85
SPATIAL_ROW_HEIGHT   <- 0.92

evaluation_path <- file.path(
  "/g/data/ym05/agri_drought/global_transferability/evaluation",
  NDVI_SOURCE,
  "weekly_matched.csv"
)
flux_et_path <- file.path(
  "/scratch/os22/yy4778/agri_drought/flux_esi_pipeline/outputs_global_fluxnet",
  "tower_window_flux_esi.csv"
)
site_path <- "/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/config/sites_normalized.csv"
index_root <- file.path(
  "/scratch/os22/yy4778/agri_drought/global/indices/highres/gapfilled",
  NDVI_SOURCE
)
figure_root <- "/g/data/ym05/agri_drought/figures/global_transferability"
true_colour_root <- file.path(
  "/g/data/ym05/agri_drought/global_transferability/reference",
  "true_colour_marked_windows"
)
true_colour_root <- Sys.getenv(
  "SMADI_TRUE_COLOUR_ROOT",
  unset = true_colour_root
)
output_suffix <- Sys.getenv("SMADI_OUTPUT_SUFFIX", unset = "")
output_base <- file.path(
  figure_root,
  sprintf("smadi_drought_propagation_%s%s", NDVI_SOURCE, output_suffix)
)
legend_base <- paste0(output_base, "_legend")
coverage_path <- file.path(
  dirname(evaluation_path),
  sprintf("drought_story_monthly_coverage%s.csv", output_suffix)
)
weekly_et_path <- file.path(
  dirname(evaluation_path),
  "weekly_flux_aet_pet_mm_day.csv"
)
window_path <- file.path(
  dirname(evaluation_path),
  "drought_story_spatial_windows_marked.csv"
)
window_path <- Sys.getenv("SMADI_WINDOW_PATH", unset = window_path)

events <- data.frame(
  site_id           = c("US-Mo3", "CH-Oe2", "CN-Dmn"),
  event_start       = as.Date(c("2023-01-01", "2022-01-01", "2021-01-01")),
  event_end         = as.Date(c("2023-12-31", "2022-12-31", "2021-12-31")),
  event_label       = c(
    "2023 Missouri drought",
    "2022 Swiss drought",
    "2021 Daman drought"
  ),
  utm_epsg          = c(32615L, 32632L, 32647L),
  true_colour_file  = c(
    "landsat89_true_colour_US-Mo3_20230101_20231231.tif",
    "landsat89_true_colour_CH-Oe2_20220101_20221231.tif",
    "landsat89_true_colour_CN-Dmn_20210101_20211231.tif"
  ),
  true_colour_label = c(
    "True colour",
    "True colour",
    "True colour"
  ),
  show_tower_marker = c(TRUE, TRUE, FALSE)
)

SCICOL <- ggsci::pal_nejm("default", alpha = 0.6)(6)

COL_SMADI   <- SCICOL[[1]]
COL_DSMADI  <- SCICOL[[2]]
COL_FLUXNET <- SCICOL[[3]]
COL_AET     <- SCICOL[[4]]
COL_PET     <- SCICOL[[5]]
COL_EVENT   <- grDevices::rgb(1, 0.8, 0.8, alpha = 0.6)
COL_MISSING <- "#FFFFFF"

# pals 1.10 exposes brewer.spectral rather than spectralRamp. Reversing its
# interpolated ramp preserves the requested Spectral scheme with high drought
# values shown in warm colours.
SMADI_PALETTE <- rev(pals::brewer.spectral(100))

assert_file <- function(path) {
  if (!file.exists(path)) {
    stop("Missing required file: ", path)
  }
}

finite_median <- function(values) {
  values <- values[is.finite(values)]
  if (length(values) == 0) {
    return(NA_real_)
  }
  stats::median(values)
}

week_floor_monday <- function(dates) {
  dates - (as.integer(format(dates, "%u")) - 1L)
}

prepare_weekly_et <- function(path) {
  assert_file(path)
  daily <- utils::read.csv(path, stringsAsFactors = FALSE)
  required_columns <- c(
    "date",
    "source",
    "site_id",
    "window_days",
    "aet_mm",
    "pet_mm"
  )
  missing_columns <- setdiff(required_columns, names(daily))
  if (length(missing_columns) > 0L) {
    stop(
      "Flux AET/PET table is missing columns: ",
      paste(missing_columns, collapse = ", ")
    )
  }
  daily$date <- as.Date(daily$date)
  daily <- daily[
    daily$source == "fluxnet" &
      daily$site_id %in% events$site_id &
      daily$window_days == 1L,
    ,
    drop = FALSE
  ]
  if (nrow(daily) == 0L) {
    stop("No 1-day FLUXNET AET/PET records were found in ", path)
  }
  daily$week <- week_floor_monday(daily$date)
  groups <- split(
    seq_len(nrow(daily)),
    interaction(daily$site_id, daily$week, drop = TRUE)
  )
  rows <- lapply(
    groups,
    function(indices) {
      data.frame(
        site_id = daily$site_id[[indices[[1]]]],
        week = daily$week[[indices[[1]]]],
        aet_mm_day = finite_median(daily$aet_mm[indices]),
        pet_mm_day = finite_median(daily$pet_mm[indices])
      )
    }
  )
  weekly <- do.call(rbind, rows)
  weekly$week <- as.Date(weekly$week, origin = "1970-01-01")
  weekly <- weekly[order(weekly$site_id, weekly$week), , drop = FALSE]
  rownames(weekly) <- NULL
  weekly
}

safe_range_summary <- function(raster) {
  values <- terra::values(raster, mat = FALSE)
  values <- values[is.finite(values)]
  if (length(values) == 0) {
    return(c(minimum = NA_real_, median = NA_real_, maximum = NA_real_))
  }
  c(
    minimum = min(values),
    median  = stats::median(values),
    maximum = max(values)
  )
}

same_sample_correlations <- function(selected) {
  complete <- complete.cases(
    selected$moderate_smadi,
    selected$highres_smadi,
    selected$tower_smadi
  )
  sample_n <- sum(complete)
  if (sample_n <= 1) {
    return(c(smadi = NA_real_, dsmadi = NA_real_, n = sample_n))
  }
  c(
    smadi = stats::cor(
      selected$moderate_smadi[complete],
      selected$tower_smadi[complete],
      method = "pearson"
    ),
    dsmadi = stats::cor(
      selected$highres_smadi[complete],
      selected$tower_smadi[complete],
      method = "pearson"
    ),
    n = sample_n
  )
}

month_sequence <- function(event_start) {
  seq.Date(event_start, by = "1 month", length.out = SPATIAL_MONTHS)
}

make_site_grid <- function(site_row, window_row, utm_epsg) {
  tower_wgs84 <- terra::vect(
    data.frame(lon = site_row$lon, lat = site_row$lat),
    geom = c("lon", "lat"),
    crs = "EPSG:4326"
  )
  tower_utm <- terra::project(tower_wgs84, sprintf("EPSG:%d", utm_epsg))
  tower_xy <- terra::crds(tower_utm)[1, ]
  if (window_row$utm_epsg != utm_epsg) {
    stop("Selected-window CRS does not match the event CRS for ", site_row$site_id)
  }
  half_size <- CHIP_SIZE_M / 2
  template <- terra::rast(
    ncols = CHIP_SIZE_M / CHIP_RES_M,
    nrows = CHIP_SIZE_M / CHIP_RES_M,
    xmin = window_row$centre_easting_m - half_size,
    xmax = window_row$centre_easting_m + half_size,
    ymin = window_row$centre_northing_m - half_size,
    ymax = window_row$centre_northing_m + half_size,
    crs = sprintf("EPSG:%d", utm_epsg)
  )
  list(
    template = template,
    tower_xy = tower_xy,
    offset_easting_m = window_row$offset_easting_m,
    offset_northing_m = window_row$offset_northing_m,
    cropland_fraction = window_row$cropland_fraction
  )
}

find_monthly_files <- function(site_id, month_start) {
  root <- file.path(index_root, site_id, "smadi_log")
  pattern <- sprintf("%s[0-9]{2}\\.tif$", format(month_start, "%Y%m"))
  sort(list.files(
    root,
    pattern = pattern,
    recursive = TRUE,
    full.names = TRUE
  ))
}

monthly_spatial_product <- function(
  site_id,
  event_label,
  month_start,
  site_grid
) {
  files <- find_monthly_files(site_id, month_start)
  empty <- site_grid$template
  terra::values(empty) <- NA_real_
  if (length(files) == 0) {
    coverage <- data.frame(
      site_id = site_id,
      event_label = event_label,
      month = format(month_start, "%Y-%m"),
      daily_raster_count = 0L,
      usable_daily_raster_count = 0L,
      monthly_finite_fraction = 0,
      monthly_minimum = NA_real_,
      monthly_median = NA_real_,
      monthly_maximum = NA_real_
    )
    return(list(raster = empty, coverage = coverage))
  }

  daily_stack <- terra::rast(files)
  daily_utm <- terra::project(
    daily_stack,
    site_grid$template,
    method = "bilinear"
  )
  daily_counts <- terra::global(daily_utm, fun = "notNA")[[1]]
  monthly <- terra::app(daily_utm, fun = finite_median)
  names(monthly) <- "dsmadi_monthly_median"
  summary <- safe_range_summary(monthly)
  finite_fraction <- sum(is.finite(terra::values(monthly, mat = FALSE))) /
    terra::ncell(monthly)
  coverage <- data.frame(
    site_id = site_id,
    event_label = event_label,
    month = format(month_start, "%Y-%m"),
    daily_raster_count = length(files),
    usable_daily_raster_count = sum(daily_counts > 0),
    monthly_finite_fraction = finite_fraction,
    monthly_minimum = unname(summary[["minimum"]]),
    monthly_median = unname(summary[["median"]]),
    monthly_maximum = unname(summary[["maximum"]])
  )
  list(raster = monthly, coverage = coverage)
}

prepare_spatial_products <- function(site_table, window_table) {
  products <- vector("list", nrow(events))
  coverage_rows <- vector("list", nrow(events) * SPATIAL_MONTHS)
  coverage_index <- 0L
  for (site_index in seq_len(nrow(events))) {
    event <- events[site_index, , drop = FALSE]
    site <- site_table[site_table$site_id == event$site_id, , drop = FALSE]
    if (nrow(site) != 1) {
      stop("Expected one site-coordinate row for ", event$site_id)
    }
    window <- window_table[
      window_table$site_id == event$site_id,
      ,
      drop = FALSE
    ]
    if (nrow(window) != 1) {
      stop("Expected one selected spatial window for ", event$site_id)
    }
    site_grid <- make_site_grid(site, window, event$utm_epsg)
    true_colour_path <- file.path(
      true_colour_root,
      event$true_colour_file
    )
    assert_file(true_colour_path)
    true_colour <- terra::rast(true_colour_path)
    if (terra::nlyr(true_colour) != 3) {
      stop("Expected three RGB bands in ", true_colour_path)
    }
    if (!terra::same.crs(true_colour, site_grid$template)) {
      true_colour <- terra::project(
        true_colour,
        site_grid$template,
        method = "bilinear"
      )
    }
    true_colour <- terra::crop(
      true_colour,
      terra::ext(site_grid$template)
    )
    months <- month_sequence(event$event_start)
    month_products <- vector("list", length(months))
    message("Preparing monthly 5 km chips for ", event$site_id, "...")
    for (month_index in seq_along(months)) {
      product <- monthly_spatial_product(
        event$site_id,
        event$event_label,
        months[[month_index]],
        site_grid
      )
      month_products[[month_index]] <- product$raster
      coverage_index <- coverage_index + 1L
      product$coverage$offset_easting_m <- site_grid$offset_easting_m
      product$coverage$offset_northing_m <- site_grid$offset_northing_m
      product$coverage$cropland_fraction <- site_grid$cropland_fraction
      coverage_rows[[coverage_index]] <- product$coverage
    }
    products[[site_index]] <- list(
      months = months,
      rasters = month_products,
      tower_xy = site_grid$tower_xy,
      true_colour = true_colour,
      true_colour_label = event$true_colour_label
    )
  }
  list(
    products = products,
    coverage = do.call(rbind, coverage_rows)
  )
}

draw_aet_pet_bars <- function(selected) {
  valid_index <- which(
    is.finite(selected$aet_mm_day) &
      is.finite(selected$pet_mm_day)
  )
  if (length(valid_index) == 0) {
    return(invisible(NULL))
  }

  pet_display <- pmin(
    pmax(selected$pet_mm_day[valid_index], 0),
    AET_PET_MAX
  )
  aet_display <- pmin(
    pmax(selected$aet_mm_day[valid_index], 0),
    pet_display
  )
  aet_top <- aet_display / AET_PET_MAX
  pet_top <- pet_display / AET_PET_MAX
  bar_half_width <- 2.7

  graphics::rect(
    xleft = selected$week[valid_index] - bar_half_width,
    xright = selected$week[valid_index] + bar_half_width,
    ybottom = 0,
    ytop = aet_top,
    col = COL_AET,
    border = NA
  )
  graphics::rect(
    xleft = selected$week[valid_index] - bar_half_width,
    xright = selected$week[valid_index] + bar_half_width,
    ybottom = aet_top,
    ytop = pet_top,
    col = COL_PET,
    border = NA
  )
  invisible(NULL)
}

draw_time_header <- function(
  panel_label,
  site_id,
  metric_legend,
  plot_width_days
) {
  entry_fractions <- c(0.155, 0.405, 0.665, 0.850, 0.935)
  key_start <- as.numeric(PLOT_START) + entry_fractions * plot_width_days
  key_end <- key_start + 0.022 * plot_width_days
  text_x <- key_start + 0.029 * plot_width_days
  legend_y <- 1.205
  line_colours <- c(COL_SMADI, COL_DSMADI, COL_FLUXNET)
  line_widths <- c(3.6, 3.6, 3.9)

  graphics::text(
    as.numeric(PLOT_START) + 0.012 * plot_width_days,
    legend_y,
    labels = sprintf("(%s) %s", panel_label, site_id),
    adj = c(0, 0.5),
    font = 2,
    cex = PANEL_TITLE_CEX
  )

  for (entry_index in seq_len(3)) {
    graphics::segments(
      key_start[[entry_index]],
      legend_y,
      key_end[[entry_index]],
      legend_y,
      col = line_colours[[entry_index]],
      lwd = line_widths[[entry_index]]
    )
    graphics::points(
      mean(c(key_start[[entry_index]], key_end[[entry_index]])),
      legend_y,
      col = line_colours[[entry_index]],
      pch = 19,
      cex = LEGEND_SYMBOL_CEX
    )
  }
  graphics::points(
    key_start[[4]] + 0.0065 * plot_width_days,
    legend_y,
    col = COL_AET,
    pch = 15,
    cex = LEGEND_SYMBOL_CEX
  )
  graphics::points(
    key_start[[5]] + 0.0065 * plot_width_days,
    legend_y,
    col = COL_PET,
    pch = 15,
    cex = LEGEND_SYMBOL_CEX
  )
  graphics::text(
    text_x,
    rep(legend_y, length(metric_legend)),
    labels = metric_legend,
    adj = c(0, 0.5),
    cex = TIME_LEGEND_CEX
  )
  invisible(NULL)
}

plot_time_panel <- function(weekly, event, panel_label) {
  selected <- weekly[weekly$site_id == event$site_id, , drop = FALSE]
  selected <- selected[
    selected$week >= PLOT_START & selected$week <= PLOT_END,
    ,
    drop = FALSE
  ]
  selected$fluxnet_smadi <- pmin(pmax(selected$tower_smadi, 0), 1)
  correlations <- same_sample_correlations(selected)
  metric_legend <- c(
    sprintf(
      "SMADI: R = %.2f (N = %d)",
      correlations[["smadi"]],
      as.integer(correlations[["n"]])
    ),
    sprintf(
      "dSMADI: R = %.2f (N = %d)",
      correlations[["dsmadi"]],
      as.integer(correlations[["n"]])
    ),
    "FLUXNET SMADI",
    "AET",
    "PET"
  )
  plot_width_days <- as.numeric(PLOT_END - PLOT_START)

  graphics::par(
    family = "Arial",
    mar = c(3.5, 10.5, 0.15, 10.5),
    mgp = c(0, 1.7, 0)
  )
  graphics::plot(
    selected$week,
    selected$moderate_smadi,
    type = "n",
    xlim = c(PLOT_START, PLOT_END),
    ylim = c(0, 1.38),
    xlab = "",
    ylab = "",
    axes = FALSE,
    xaxs = "i",
    yaxs = "i"
  )
  graphics::rect(
    xleft = event$event_start,
    xright = event$event_end,
    ybottom = 0,
    ytop = 1,
    col = COL_EVENT,
    border = NA
  )
  draw_aet_pet_bars(selected)

  graphics::lines(
    selected$week,
    selected$fluxnet_smadi,
    col = COL_FLUXNET,
    lwd = 2.3
  )
  graphics::points(
    selected$week,
    selected$fluxnet_smadi,
    col = COL_FLUXNET,
    pch = 19,
    cex = TIME_POINT_CEX
  )
  graphics::lines(
    selected$week,
    selected$moderate_smadi,
    col = COL_SMADI,
    lwd = 2
  )
  graphics::points(
    selected$week,
    selected$moderate_smadi,
    col = COL_SMADI,
    pch = 19,
    cex = TIME_POINT_CEX
  )
  graphics::lines(
    selected$week,
    selected$highres_smadi,
    col = COL_DSMADI,
    lwd = 2
  )
  graphics::points(
    selected$week,
    selected$highres_smadi,
    col = COL_DSMADI,
    pch = 19,
    cex = TIME_POINT_CEX
  )

  draw_time_header(
    panel_label,
    event$site_id,
    metric_legend,
    plot_width_days
  )

  year_ticks <- seq.Date(
    as.Date("2016-01-01"),
    as.Date("2024-01-01"),
    by = "1 year"
  )
  graphics::axis.Date(
    1,
    at = year_ticks,
    format = "%Y",
    cex.axis = AXIS_LABEL_CEX
  )
  graphics::axis(
    2,
    at = seq(0, 1, by = 0.25),
    labels = c("", sprintf("%.2f", seq(0.25, 1, by = 0.25))),
    las = 1,
    cex.axis = AXIS_LABEL_CEX
  )
  graphics::axis(
    4,
    at = AET_PET_TICKS / AET_PET_MAX,
    labels = AET_PET_TICKS,
    las = 1,
    cex.axis = AXIS_LABEL_CEX
  )
  graphics::mtext(
    "SMADI",
    side = 2,
    line = 7.8,
    cex = Y_AXIS_TITLE_CEX,
    xpd = NA
  )
  graphics::mtext(
    expression(
      plain("AET & PET (mm ") * plain("day")^{-1} * plain(")")
    ),
    side = 4,
    line = 6.6,
    cex = Y_AXIS_TITLE_CEX,
    xpd = NA
  )
  graphics::box()
  invisible(NULL)
}

raster_color_image <- function(raster) {
  values <- terra::as.matrix(raster, wide = TRUE)
  finite_values <- pmin(pmax(values, 0), 1)
  color_index <- findInterval(
    finite_values,
    seq(0, 1, length.out = length(SMADI_PALETTE) + 1),
    all.inside = TRUE
  )
  colors <- matrix(
    SMADI_PALETTE[color_index],
    nrow = nrow(values),
    ncol = ncol(values)
  )
  colors[!is.finite(values)] <- COL_MISSING
  grDevices::as.raster(colors)
}

true_colour_raster_image <- function(raster) {
  channels <- lapply(
    seq_len(3),
    function(layer_index) {
      values <- terra::as.matrix(raster[[layer_index]], wide = TRUE)
      display <- pmin(
        pmax(
          (values - TRUE_COLOUR_MIN) /
            (TRUE_COLOUR_MAX - TRUE_COLOUR_MIN),
          0
        ),
        1
      )
      display^TRUE_COLOUR_GAMMA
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
  colors <- matrix(
    grDevices::rgb(
      channels[[1]],
      channels[[2]],
      channels[[3]],
      maxColorValue = 1
    ),
    nrow = nrow(channels[[1]]),
    ncol = ncol(channels[[1]])
  )
  colors[missing] <- COL_MISSING
  grDevices::as.raster(colors)
}

draw_tower_marker <- function(tower_xy) {
  graphics::points(
    tower_xy[[1]],
    tower_xy[[2]],
    pch = 3,
    cex = 0.78,
    lwd = 2.2,
    col = "#FFFFFF"
  )
  graphics::points(
    tower_xy[[1]],
    tower_xy[[2]],
    pch = 3,
    cex = 0.68,
    lwd = 1.1,
    col = "#000000"
  )
  invisible(NULL)
}

plot_spatial_chip <- function(
  raster,
  month_start,
  tower_xy,
  show_tower_marker
) {
  graphics::par(
    family = "Arial",
    mar = c(0, 0, 3.6, 0),
    mgp = c(0, 0, 0)
  )
  values <- terra::values(raster, mat = FALSE)
  graphics::plot.new()
  graphics::plot.window(
    xlim = c(terra::xmin(raster), terra::xmax(raster)),
    ylim = c(terra::ymin(raster), terra::ymax(raster)),
    xaxs = "i",
    yaxs = "i",
    asp = 1
  )
  graphics::rasterImage(
    raster_color_image(raster),
    terra::xmin(raster),
    terra::ymin(raster),
    terra::xmax(raster),
    terra::ymax(raster),
    interpolate = FALSE
  )
  if (!any(is.finite(values))) {
    graphics::text(
      mean(c(terra::xmin(raster), terra::xmax(raster))),
      mean(c(terra::ymin(raster), terra::ymax(raster))),
      "No finite\ndata",
      cex = AXIS_LABEL_CEX,
      col = "#666666"
    )
  }
  if (isTRUE(show_tower_marker)) {
    draw_tower_marker(tower_xy)
  }
  graphics::title(
    main = format(month_start, "%b"),
    line = 0.75,
    cex.main = MONTH_LABEL_CEX,
    font.main = 1
  )
  graphics::box(col = "#6B6B6B", lwd = 0.6)
  invisible(NULL)
}

plot_true_colour_chip <- function(
  raster,
  label,
  tower_xy,
  show_tower_marker
) {
  graphics::par(
    family = "Arial",
    mar = c(0, 0, 3.6, 0),
    mgp = c(0, 0, 0)
  )
  graphics::plot.new()
  graphics::plot.window(
    xlim = c(terra::xmin(raster), terra::xmax(raster)),
    ylim = c(terra::ymin(raster), terra::ymax(raster)),
    xaxs = "i",
    yaxs = "i",
    asp = 1
  )
  graphics::rasterImage(
    true_colour_raster_image(raster),
    terra::xmin(raster),
    terra::ymin(raster),
    terra::xmax(raster),
    terra::ymax(raster),
    interpolate = FALSE
  )
  if (isTRUE(show_tower_marker)) {
    draw_tower_marker(tower_xy)
  }
  graphics::title(
    main = label,
    line = 0.75,
    cex.main = MONTH_LABEL_CEX,
    font.main = 2,
    xpd = NA
  )
  graphics::box(col = "#111111", lwd = 2.4)
  invisible(NULL)
}

draw_standalone_legend <- function() {
  bar_left    <- 0.06
  bar_right   <- 0.94
  bar_bottom  <- 0.42
  bar_top     <- 0.63
  tick_bottom <- 0.35
  label_y     <- 0.27
  title_y     <- 0.76

  graphics::par(family = "Arial", mar = c(0, 0, 0, 0))
  graphics::plot.new()
  graphics::plot.window(
    xlim = c(0, 1),
    ylim = c(0, 1),
    xaxs = "i",
    yaxs = "i"
  )
  color_breaks <- seq(
    bar_left,
    bar_right,
    length.out = length(SMADI_PALETTE) + 1
  )
  for (color_index in seq_along(SMADI_PALETTE)) {
    graphics::rect(
      color_breaks[[color_index]],
      bar_bottom,
      color_breaks[[color_index + 1]],
      bar_top,
      col = SMADI_PALETTE[[color_index]],
      border = NA
    )
  }
  graphics::rect(
    bar_left,
    bar_bottom,
    bar_right,
    bar_top,
    border = "#333333",
    lwd = 1.3
  )
  tick_values <- seq(0, 1, by = 0.25)
  tick_x <- bar_left + tick_values * (bar_right - bar_left)
  graphics::segments(
    tick_x,
    bar_bottom,
    tick_x,
    tick_bottom,
    col = "#333333",
    lwd = 1.3
  )
  graphics::text(
    tick_x,
    rep(label_y, length(tick_x)),
    labels = sprintf("%.2f", tick_values),
    adj = c(0.5, 0.5),
    cex = AXIS_LABEL_CEX
  )
  graphics::text(
    mean(c(bar_left, bar_right)),
    title_y,
    labels = "dSMADI",
    adj = c(0.5, 0.5),
    cex = AXIS_LABEL_CEX
  )
  invisible(NULL)
}

figure_layout <- function() {
  layout_rows <- nrow(events) * 3L + nrow(events) - 1L
  layout_matrix <- matrix(0L, nrow = layout_rows, ncol = SPATIAL_COLUMNS)
  layout_heights <- numeric(layout_rows)
  next_panel <- 1L
  layout_row <- 1L
  for (pair_index in seq_len(nrow(events))) {
    layout_matrix[layout_row, ] <- next_panel
    layout_heights[[layout_row]] <- TIME_ROW_HEIGHT
    next_panel <- next_panel + 1L
    layout_row <- layout_row + 1L
    layout_heights[[layout_row]] <- TIME_SPATIAL_GAP
    layout_row <- layout_row + 1L
    layout_matrix[layout_row, seq_len(SPATIAL_MONTHS)] <- seq.int(
      next_panel,
      length.out = SPATIAL_MONTHS
    )
    layout_matrix[layout_row, SPATIAL_COLUMNS] <-
      next_panel + SPATIAL_MONTHS
    layout_heights[[layout_row]] <- SPATIAL_ROW_HEIGHT
    next_panel <- next_panel + SPATIAL_MONTHS + 1L
    if (pair_index < nrow(events)) {
      layout_row <- layout_row + 1L
      layout_heights[[layout_row]] <- PAIR_SPACER_HEIGHT
    }
    layout_row <- layout_row + 1L
  }
  graphics::layout(
    layout_matrix,
    widths = c(
      rep(1, SPATIAL_MONTHS),
      TRUE_COLOUR_GAP,
      1
    ),
    heights = layout_heights,
    respect = FALSE
  )
}

draw_figure <- function(weekly, spatial_products) {
  figure_layout()
  graphics::par(oma = c(0.8, 1.2, 0.8, 1.2))
  time_panel_labels <- c("a", "b", "c")

  for (site_index in seq_len(nrow(events))) {
    event <- events[site_index, , drop = FALSE]
    plot_time_panel(
      weekly,
      event,
      time_panel_labels[[site_index]]
    )

    for (month_index in seq_len(SPATIAL_MONTHS)) {
      plot_spatial_chip(
        spatial_products[[site_index]]$rasters[[month_index]],
        spatial_products[[site_index]]$months[[month_index]],
        spatial_products[[site_index]]$tower_xy,
        event$show_tower_marker
      )
    }
    plot_true_colour_chip(
      spatial_products[[site_index]]$true_colour,
      spatial_products[[site_index]]$true_colour_label,
      spatial_products[[site_index]]$tower_xy,
      event$show_tower_marker
    )
  }
  invisible(NULL)
}

open_png <- function(path) {
  grDevices::png(
    filename = path,
    width = FIGURE_WIDTH_IN * OUTPUT_DPI,
    height = FIGURE_HEIGHT_IN * OUTPUT_DPI,
    res = OUTPUT_DPI,
    type = "cairo",
    family = "Arial",
    bg = "white"
  )
}

open_pdf <- function(path) {
  grDevices::cairo_pdf(
    filename = path,
    width = FIGURE_WIDTH_IN,
    height = FIGURE_HEIGHT_IN,
    family = "Arial",
    bg = "white"
  )
}

open_legend_png <- function(path) {
  grDevices::png(
    filename = path,
    width = FIGURE_WIDTH_IN * OUTPUT_DPI,
    height = LEGEND_HEIGHT_IN * OUTPUT_DPI,
    res = OUTPUT_DPI,
    type = "cairo",
    family = "Arial",
    bg = "white"
  )
}

open_legend_pdf <- function(path) {
  grDevices::cairo_pdf(
    filename = path,
    width = FIGURE_WIDTH_IN,
    height = LEGEND_HEIGHT_IN,
    family = "Arial",
    bg = "white"
  )
}

run <- function() {
  dir.create(figure_root, recursive = TRUE, showWarnings = FALSE)
  if (identical(Sys.getenv("SMADI_LEGEND_ONLY", unset = "0"), "1")) {
    legend_png_path <- paste0(legend_base, ".png")
    legend_pdf_path <- paste0(legend_base, ".pdf")
    message("Rendering standalone legend only...")
    open_legend_png(legend_png_path)
    tryCatch(
      draw_standalone_legend(),
      finally = grDevices::dev.off()
    )
    open_legend_pdf(legend_pdf_path)
    tryCatch(
      draw_standalone_legend(),
      finally = grDevices::dev.off()
    )
    message("Wrote: ", legend_png_path)
    message("Wrote: ", legend_pdf_path)
    return(invisible(0L))
  }

  assert_file(evaluation_path)
  assert_file(flux_et_path)
  assert_file(site_path)
  assert_file(window_path)
  monthly_median_check <- finite_median(c(0.2, NA, 0.3, 0.5))
  if (!isTRUE(all.equal(monthly_median_check, 0.3))) {
    stop("The NA-tolerant monthly median check failed.")
  }

  weekly <- utils::read.csv(evaluation_path, stringsAsFactors = FALSE)
  weekly$week <- as.Date(weekly$week)
  weekly_et <- prepare_weekly_et(flux_et_path)
  utils::write.csv(weekly_et, weekly_et_path, row.names = FALSE)
  weekly <- merge(
    weekly,
    weekly_et,
    by = c("site_id", "week"),
    all.x = TRUE,
    sort = TRUE
  )
  site_table <- utils::read.csv(site_path, stringsAsFactors = FALSE)
  window_table <- utils::read.csv(window_path, stringsAsFactors = FALSE)
  prepared <- prepare_spatial_products(site_table, window_table)
  utils::write.csv(prepared$coverage, coverage_path, row.names = FALSE)

  png_path <- paste0(output_base, ".png")
  pdf_path <- paste0(output_base, ".pdf")
  legend_png_path <- paste0(legend_base, ".png")
  legend_pdf_path <- paste0(legend_base, ".pdf")
  message("Rendering PNG figure...")
  open_png(png_path)
  tryCatch(
    draw_figure(weekly, prepared$products),
    finally = grDevices::dev.off()
  )
  message("Rendering PDF figure...")
  open_pdf(pdf_path)
  tryCatch(
    draw_figure(weekly, prepared$products),
    finally = grDevices::dev.off()
  )
  message("Rendering standalone legend...")
  open_legend_png(legend_png_path)
  tryCatch(
    draw_standalone_legend(),
    finally = grDevices::dev.off()
  )
  open_legend_pdf(legend_pdf_path)
  tryCatch(
    draw_standalone_legend(),
    finally = grDevices::dev.off()
  )

  message("Wrote: ", png_path)
  message("Wrote: ", pdf_path)
  message("Wrote: ", legend_png_path)
  message("Wrote: ", legend_pdf_path)
  message("Wrote: ", coverage_path)
  message("Wrote: ", weekly_et_path)
  invisible(0L)
}

status <- tryCatch(
  run(),
  error = function(error) {
    message("ERROR: ", conditionMessage(error))
    2L
  }
)
quit(status = status)
