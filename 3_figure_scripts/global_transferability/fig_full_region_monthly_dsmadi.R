#!/usr/bin/env Rscript
# Script: fig_full_region_monthly_dsmadi.R
# Objective: Plot four years of full-region monthly median dSMADI with explicit spatial-coverage and input-file diagnostics.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-08-24
# Last updated: 2026-08-25
# Inputs: SITE_ID, START_YEAR, and END_YEAR arguments; daily full-region MODIS dSMADI GeoTIFFs; normalized site coordinates.
# Outputs: One PNG/PDF 4-by-12 monthly diagnostic figure and one monthly coverage CSV for the requested site-period.
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/global_transferability/fig_full_region_monthly_dsmadi.R --site CH-Oe2 --start-year 2016 --end-year 2019
# Dependencies: R packages terra and pals; R base packages graphics, grDevices, stats, and utils; Arial font

options(stringsAsFactors = FALSE)

if (!requireNamespace("terra", quietly = TRUE)) {
  stop("The terra package is required.")
}
if (!requireNamespace("pals", quietly = TRUE)) {
  stop("The pals package is required.")
}

NDVI_SOURCE       <- "modis"
INDEX_NAME        <- "smadi_log"
EXPECTED_YEARS    <- 4L
OUTPUT_DPI        <- 300
FIGURE_WIDTH_IN   <- 24
FIGURE_HEIGHT_IN  <- 9.1
FONT_FAMILY       <- "Arial"
FONT_CEX          <- 0.92
TITLE_CEX         <- 1.35
MONTH_CEX         <- 0.95
YEAR_CEX          <- 1.02
ANNOTATION_CEX    <- 0.57
COL_MISSING       <- "#E6E6E6"
COL_BORDER        <- "#6F6F6F"
COL_LOW_COVERAGE  <- "#BC3C29"
COL_TOWER_OUTLINE <- "#FFFFFF"
COL_TOWER         <- "#000000"
LOW_COVERAGE      <- 0.90
SMADI_PALETTE     <- rev(pals::brewer.spectral(100))

input_root <- file.path(
  "/scratch/os22/yy4778/agri_drought/global/indices/highres/gapfilled",
  NDVI_SOURCE
)
site_path <- "/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/config/sites_normalized.csv"
figure_root <- file.path(
  "/g/data/ym05/agri_drought/figures/global_transferability",
  "full_region_monthly"
)
coverage_root <- file.path(
  "/g/data/ym05/agri_drought/global_transferability/evaluation",
  NDVI_SOURCE,
  "full_region_monthly"
)

get_argument <- function(arguments, flag) {
  flag_index <- match(flag, arguments)
  if (is.na(flag_index) || flag_index == length(arguments)) {
    stop("Missing required argument: ", flag)
  }
  arguments[[flag_index + 1L]]
}

assert_file <- function(path) {
  if (!file.exists(path)) {
    stop("Missing required file: ", path)
  }
}

month_sequence <- function(start_year, end_year) {
  seq.Date(
    as.Date(sprintf("%d-01-01", start_year)),
    as.Date(sprintf("%d-12-01", end_year)),
    by = "1 month"
  )
}

next_month <- function(month_start) {
  seq.Date(month_start, by = "1 month", length.out = 2L)[[2L]]
}

find_month_files <- function(site_id, month_start) {
  year_root <- file.path(
    input_root,
    site_id,
    INDEX_NAME,
    format(month_start, "%Y")
  )
  if (!dir.exists(year_root)) {
    return(character())
  }
  pattern <- sprintf(
    "_%s[0-9]{2}\\.tif$",
    format(month_start, "%Y%m")
  )
  sort(list.files(
    year_root,
    pattern = pattern,
    full.names = TRUE
  ))
}

safe_range_summary <- function(raster) {
  values <- terra::values(raster, mat = FALSE)
  values <- values[is.finite(values)]
  if (length(values) == 0L) {
    return(c(minimum = NA_real_, median = NA_real_, maximum = NA_real_))
  }
  c(
    minimum = min(values),
    median  = stats::median(values),
    maximum = max(values)
  )
}

empty_raster <- function(template) {
  output <- template[[1L]]
  terra::values(output) <- NA_real_
  output
}

monthly_product <- function(
  site_id,
  month_start,
  template,
  cache_root
) {
  files <- find_month_files(site_id, month_start)
  expected_days <- as.integer(next_month(month_start) - month_start)
  if (length(files) == 0L) {
    coverage <- data.frame(
      site_id                   = site_id,
      year                      = as.integer(format(month_start, "%Y")),
      month                     = as.integer(format(month_start, "%m")),
      year_month                = format(month_start, "%Y-%m"),
      expected_calendar_days    = expected_days,
      daily_raster_count        = 0L,
      usable_daily_raster_count = 0L,
      monthly_finite_fraction   = 0,
      mean_daily_finite_fraction = 0,
      monthly_minimum           = NA_real_,
      monthly_median            = NA_real_,
      monthly_maximum           = NA_real_
    )
    return(list(raster = empty_raster(template), coverage = coverage))
  }

  daily <- terra::rast(files)
  if (!terra::compareGeom(daily[[1L]], template, stopOnError = FALSE)) {
    stop("Raster geometry mismatch for ", site_id, " ", format(month_start, "%Y-%m"))
  }
  finite_counts <- terra::global(daily, fun = "notNA")[[1L]]
  cache_path <- file.path(
    cache_root,
    sprintf("%s_%s_monthly_median.tif", site_id, format(month_start, "%Y%m"))
  )
  monthly <- terra::app(
    daily,
    fun = stats::median,
    na.rm = TRUE,
    filename = cache_path,
    overwrite = TRUE,
    wopt = list(
      datatype = "FLT4S",
      gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3")
    )
  )
  names(monthly) <- "dsmadi_monthly_median"
  monthly_finite_count <- terra::global(monthly, fun = "notNA")[[1L]]
  summary <- safe_range_summary(monthly)
  coverage <- data.frame(
    site_id                    = site_id,
    year                       = as.integer(format(month_start, "%Y")),
    month                      = as.integer(format(month_start, "%m")),
    year_month                 = format(month_start, "%Y-%m"),
    expected_calendar_days     = expected_days,
    daily_raster_count         = length(files),
    usable_daily_raster_count  = sum(finite_counts > 0),
    monthly_finite_fraction    = monthly_finite_count / terra::ncell(monthly),
    mean_daily_finite_fraction = sum(finite_counts) /
      (terra::ncell(daily) * terra::nlyr(daily)),
    monthly_minimum            = unname(summary[["minimum"]]),
    monthly_median             = unname(summary[["median"]]),
    monthly_maximum            = unname(summary[["maximum"]])
  )
  list(raster = monthly, coverage = coverage)
}

raster_color_image <- function(raster) {
  values <- terra::as.matrix(raster, wide = TRUE)
  finite_values <- pmin(pmax(values, 0), 1)
  color_index <- findInterval(
    finite_values,
    seq(0, 1, length.out = length(SMADI_PALETTE) + 1L),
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

draw_tower_marker <- function(longitude, latitude) {
  graphics::points(
    longitude,
    latitude,
    pch = 3,
    cex = 0.58,
    lwd = 2.2,
    col = COL_TOWER_OUTLINE
  )
  graphics::points(
    longitude,
    latitude,
    pch = 3,
    cex = 0.50,
    lwd = 1.0,
    col = COL_TOWER
  )
  invisible(NULL)
}

draw_month_panel <- function(raster, coverage, site_longitude, site_latitude) {
  graphics::par(
    family = FONT_FAMILY,
    mar = c(0, 0, 0, 0),
    xaxs = "i",
    yaxs = "i"
  )
  extent <- terra::ext(raster)
  graphics::plot.new()
  graphics::plot.window(
    xlim = c(extent$xmin, extent$xmax),
    ylim = c(extent$ymin, extent$ymax),
    asp = 1
  )
  graphics::rasterImage(
    raster_color_image(raster),
    extent$xmin,
    extent$ymin,
    extent$xmax,
    extent$ymax,
    interpolate = FALSE
  )
  draw_tower_marker(site_longitude, site_latitude)

  x_width <- extent$xmax - extent$xmin
  y_height <- extent$ymax - extent$ymin
  box_width <- 0.29 * x_width
  box_height <- 0.19 * y_height
  annotation_color <- if (
    coverage$monthly_finite_fraction < LOW_COVERAGE
  ) {
    COL_LOW_COVERAGE
  } else {
    "#222222"
  }
  graphics::rect(
    extent$xmin,
    extent$ymin,
    extent$xmin + box_width,
    extent$ymin + box_height,
    col = grDevices::adjustcolor("white", alpha.f = 0.84),
    border = NA
  )
  annotation <- sprintf(
    "C %.1f%%\nF %d/%d\nU %d d",
    100 * coverage$monthly_finite_fraction,
    coverage$daily_raster_count,
    coverage$expected_calendar_days,
    coverage$usable_daily_raster_count
  )
  graphics::text(
    extent$xmin + 0.015 * x_width,
    extent$ymin + 0.015 * y_height,
    labels = annotation,
    adj = c(0, 0),
    cex = ANNOTATION_CEX,
    col = annotation_color
  )
  border_color <- if (
    coverage$monthly_finite_fraction < LOW_COVERAGE
  ) {
    COL_LOW_COVERAGE
  } else {
    COL_BORDER
  }
  graphics::box(
    col = border_color,
    lwd = if (coverage$monthly_finite_fraction < LOW_COVERAGE) 1.5 else 0.6
  )
  invisible(NULL)
}

draw_header_cell <- function(label, font = 1L, rotation = 0) {
  graphics::par(family = FONT_FAMILY, mar = c(0, 0, 0, 0))
  graphics::plot.new()
  graphics::text(
    0.5,
    0.5,
    labels = label,
    font = font,
    srt = rotation,
    cex = if (rotation == 0) MONTH_CEX else YEAR_CEX
  )
  invisible(NULL)
}

draw_colorbar <- function(raster) {
  graphics::par(family = FONT_FAMILY, mar = c(0, 0, 0, 0))
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  x_start <- 0.13
  x_end <- 0.62
  y_bottom <- 0.43
  y_top <- 0.69
  color_breaks <- seq(x_start, x_end, length.out = length(SMADI_PALETTE) + 1L)
  for (color_index in seq_along(SMADI_PALETTE)) {
    graphics::rect(
      color_breaks[[color_index]],
      y_bottom,
      color_breaks[[color_index + 1L]],
      y_top,
      col = SMADI_PALETTE[[color_index]],
      border = NA
    )
  }
  graphics::rect(x_start, y_bottom, x_end, y_top, border = "#333333", lwd = 0.7)
  tick_values <- seq(0, 1, by = 0.25)
  tick_locations <- x_start + tick_values * (x_end - x_start)
  graphics::segments(tick_locations, y_bottom, tick_locations, y_bottom - 0.07)
  graphics::text(
    tick_locations,
    y_bottom - 0.10,
    labels = sprintf("%.2f", tick_values),
    adj = c(0.5, 1),
    cex = FONT_CEX
  )
  graphics::text(
    mean(c(x_start, x_end)),
    y_top + 0.09,
    labels = "dSMADI (monthly median of daily values)",
    cex = FONT_CEX
  )

  graphics::rect(0.66, y_bottom, 0.685, y_top, col = COL_MISSING, border = "#333333")
  graphics::text(0.695, mean(c(y_bottom, y_top)), "No data", adj = c(0, 0.5), cex = FONT_CEX)
  graphics::points(0.79, mean(c(y_bottom, y_top)), pch = 3, cex = 0.8, lwd = 1.2)
  graphics::text(0.805, mean(c(y_bottom, y_top)), "Flux tower", adj = c(0, 0.5), cex = FONT_CEX)
  graphics::text(
    0.13,
    0.12,
    labels = sprintf(
      "Native extent: %.3f to %.3f degrees longitude; %.3f to %.3f degrees latitude. C = finite monthly area; F = files/calendar days; U = files with any finite pixel.",
      terra::xmin(raster),
      terra::xmax(raster),
      terra::ymin(raster),
      terra::ymax(raster)
    ),
    adj = c(0, 0.5),
    cex = FONT_CEX
  )
  invisible(NULL)
}

figure_layout <- function() {
  layout_matrix <- matrix(0L, nrow = 6L, ncol = 13L)
  next_panel <- 1L
  layout_matrix[1L, 1L] <- next_panel
  next_panel <- next_panel + 1L
  layout_matrix[1L, 2L:13L] <- seq.int(next_panel, length.out = 12L)
  next_panel <- next_panel + 12L
  for (year_row in seq_len(EXPECTED_YEARS)) {
    layout_matrix[year_row + 1L, 1L] <- next_panel
    next_panel <- next_panel + 1L
    layout_matrix[year_row + 1L, 2L:13L] <- seq.int(
      next_panel,
      length.out = 12L
    )
    next_panel <- next_panel + 12L
  }
  layout_matrix[6L, ] <- next_panel
  graphics::layout(
    layout_matrix,
    widths = c(0.58, rep(1, 12L)),
    heights = c(0.30, rep(1, EXPECTED_YEARS), 0.43),
    respect = TRUE
  )
}

draw_figure <- function(
  site_id,
  start_year,
  end_year,
  products,
  coverage,
  site_longitude,
  site_latitude
) {
  figure_layout()
  graphics::par(oma = c(0.2, 0.2, 1.35, 0.2))
  draw_header_cell("")
  for (month_label in month.abb) {
    draw_header_cell(month_label)
  }
  for (year in seq.int(start_year, end_year)) {
    draw_header_cell(as.character(year), font = 2L, rotation = 90)
    selected_rows <- which(coverage$year == year)
    for (row_index in selected_rows) {
      draw_month_panel(
        products[[row_index]],
        coverage[row_index, , drop = FALSE],
        site_longitude,
        site_latitude
      )
    }
  }
  draw_colorbar(products[[1L]])
  graphics::mtext(
    sprintf(
      "%s full-region monthly dSMADI, %d to %d",
      site_id,
      start_year,
      end_year
    ),
    side = 3,
    outer = TRUE,
    line = 0.25,
    font = 2,
    cex = TITLE_CEX,
    family = FONT_FAMILY
  )
  invisible(NULL)
}

open_png <- function(path) {
  grDevices::png(
    filename = path,
    width = FIGURE_WIDTH_IN * OUTPUT_DPI,
    height = FIGURE_HEIGHT_IN * OUTPUT_DPI,
    res = OUTPUT_DPI,
    type = "cairo",
    family = FONT_FAMILY,
    bg = "white"
  )
}

open_pdf <- function(path) {
  grDevices::cairo_pdf(
    filename = path,
    width = FIGURE_WIDTH_IN,
    height = FIGURE_HEIGHT_IN,
    family = FONT_FAMILY,
    bg = "white"
  )
}

run <- function() {
  arguments <- commandArgs(trailingOnly = TRUE)
  site_id <- get_argument(arguments, "--site")
  start_year <- as.integer(get_argument(arguments, "--start-year"))
  end_year <- as.integer(get_argument(arguments, "--end-year"))
  if (site_id %in% c("CH-Oe2", "US-Mo3") == FALSE) {
    stop("--site must be CH-Oe2 or US-Mo3")
  }
  if (
    !is.finite(start_year) ||
      !is.finite(end_year) ||
      end_year - start_year + 1L != EXPECTED_YEARS
  ) {
    stop("The requested interval must contain exactly four calendar years.")
  }

  assert_file(site_path)
  site_table <- utils::read.csv(site_path, stringsAsFactors = FALSE)
  site <- site_table[site_table$site_id == site_id, , drop = FALSE]
  if (nrow(site) != 1L) {
    stop("Expected exactly one coordinate row for ", site_id)
  }
  months <- month_sequence(start_year, end_year)
  all_files <- unlist(lapply(months, find_month_files, site_id = site_id))
  if (length(all_files) == 0L) {
    stop("No dSMADI rasters found for ", site_id, " ", start_year, " to ", end_year)
  }
  template <- terra::rast(all_files[[1L]])

  cache_root <- file.path(
    Sys.getenv("TMPDIR", unset = tempdir()),
    sprintf("full_region_monthly_%s_%d_%d", site_id, start_year, end_year)
  )
  dir.create(cache_root, recursive = TRUE, showWarnings = FALSE)
  terra::terraOptions(tempdir = cache_root, memfrac = 0.65, progress = 1)
  dir.create(figure_root, recursive = TRUE, showWarnings = FALSE)
  dir.create(coverage_root, recursive = TRUE, showWarnings = FALSE)

  products <- vector("list", length(months))
  coverage_rows <- vector("list", length(months))
  for (month_index in seq_along(months)) {
    message(
      "Compositing ",
      site_id,
      " ",
      format(months[[month_index]], "%Y-%m"),
      "..."
    )
    result <- monthly_product(
      site_id,
      months[[month_index]],
      template,
      cache_root
    )
    products[[month_index]] <- result$raster
    coverage_rows[[month_index]] <- result$coverage
  }
  coverage <- do.call(rbind, coverage_rows)
  coverage$start_year <- start_year
  coverage$end_year <- end_year
  coverage$xmin <- terra::xmin(template)
  coverage$xmax <- terra::xmax(template)
  coverage$ymin <- terra::ymin(template)
  coverage$ymax <- terra::ymax(template)
  coverage$aggregation <- "pixel-wise median of finite daily dSMADI values"
  coverage$missing_display <- "grey"

  file_stem <- sprintf(
    "dsmadi_full_region_monthly_%s_%d_%d",
    site_id,
    start_year,
    end_year
  )
  coverage_path <- file.path(coverage_root, paste0(file_stem, "_coverage.csv"))
  png_path <- file.path(figure_root, paste0(file_stem, ".png"))
  pdf_path <- file.path(figure_root, paste0(file_stem, ".pdf"))
  utils::write.csv(coverage, coverage_path, row.names = FALSE)

  message("Rendering PNG figure...")
  open_png(png_path)
  tryCatch(
    draw_figure(
      site_id,
      start_year,
      end_year,
      products,
      coverage,
      site$lon,
      site$lat
    ),
    finally = grDevices::dev.off()
  )
  message("Rendering PDF figure...")
  open_pdf(pdf_path)
  tryCatch(
    draw_figure(
      site_id,
      start_year,
      end_year,
      products,
      coverage,
      site$lon,
      site$lat
    ),
    finally = grDevices::dev.off()
  )
  message("Wrote: ", png_path)
  message("Wrote: ", pdf_path)
  message("Wrote: ", coverage_path)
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
