#!/usr/bin/env Rscript
# Script: fig_global_smadi_components_july.R
# Objective: Illustrate July dSMADI components and quantify component-specific spatial gaps for three global transferability sites.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-08-23
# Last updated: 2026-08-25
# Inputs: Selected spatial-window CSV, normalized site coordinates, daily MODIS/VIIRS high-resolution condition-index GeoTIFFs, July Landsat 8/9 RGB composites, and gap-fill inventories.
# Outputs: PNG/PDF July component figure plus July and event-period coverage, gap-attribution, source-equivalence, and upstream-inventory CSV files.
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/global_transferability/fig_global_smadi_components_july.R
# Dependencies: R package terra; R base packages grDevices, graphics, stats, utils; Arial font

options(stringsAsFactors = FALSE)

if (!requireNamespace("terra", quietly = TRUE)) {
  stop("The terra package is required.")
}

CHIP_SIZE_M <- 5000
CHIP_RES_M  <- 100
NDVI_LAG_D  <- 14L
INDEX_MIN   <- 0
INDEX_MAX   <- 1
COL_MISSING <- "#D9D9D9"

project_root <- "/g/data/ym05/agri_drought"
repo_root <- "/g/data/ym05/github/yuyi13/dSMADI"
scratch_root <- "/scratch/os22/yy4778/agri_drought/global"
index_root <- file.path(scratch_root, "indices", "highres", "gapfilled")
inventory_root <- file.path(scratch_root, "inventory")
site_path <- file.path(
  repo_root,
  "2_experimental_scripts",
  "global_transferability",
  "config",
  "sites_normalized.csv"
)
window_path <- file.path(
  project_root,
  "global_transferability",
  "evaluation",
  "modis",
  "drought_story_spatial_windows.csv"
)
true_colour_root <- file.path(
  project_root,
  "global_transferability",
  "reference",
  "true_colour"
)
audit_root <- file.path(
  project_root,
  "global_transferability",
  "evaluation",
  "component_audit"
)
figure_root <- file.path(project_root, "figures", "global_transferability")
output_base <- file.path(
  figure_root,
  "smadi_components_july_modis_viirs"
)
coverage_path <- file.path(audit_root, "event_monthly_component_coverage.csv")
gap_path <- file.path(audit_root, "event_monthly_gap_attribution.csv")
july_path <- file.path(audit_root, "july_component_coverage.csv")
equivalence_path <- file.path(audit_root, "july_common_component_equivalence.csv")
inventory_path <- file.path(audit_root, "july_upstream_gapfill_inventory.csv")

events <- data.frame(
  site_id     = c("CH-Oe2", "US-Mo3", "CN-Dmn"),
  event_start = as.Date(c("2022-01-01", "2023-01-01", "2021-03-01")),
  event_end   = as.Date(c("2022-12-31", "2023-12-31", "2022-02-28")),
  july_start  = as.Date(c("2022-07-01", "2023-07-01", "2021-07-01")),
  utm_epsg    = c(32632L, 32615L, 32647L)
)

INDEX_PALETTE <- grDevices::colorRampPalette(
  c("#FFFFFF", "#FFDC91", "#E18727", "#BC3C29"),
  space = "Lab"
)(120)

assert_file <- function(path) {
  if (!file.exists(path)) {
    stop("Missing required file: ", path)
  }
}

finite_median <- function(values) {
  values <- values[is.finite(values)]
  if (length(values) == 0L) {
    return(NA_real_)
  }
  stats::median(values)
}

month_sequence <- function(start, end) {
  seq.Date(
    as.Date(format(start, "%Y-%m-01")),
    as.Date(format(end, "%Y-%m-01")),
    by = "1 month"
  )
}

make_site_grid <- function(site_row, window_row, utm_epsg) {
  tower_wgs84 <- terra::vect(
    data.frame(lon = site_row$lon, lat = site_row$lat),
    geom = c("lon", "lat"),
    crs = "EPSG:4326"
  )
  tower_utm <- terra::project(tower_wgs84, sprintf("EPSG:%d", utm_epsg))
  tower_xy <- terra::crds(tower_utm)[1, ]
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
  list(template = template, tower_xy = tower_xy)
}

find_component_files <- function(source, site_id, component, month_start) {
  component_root <- file.path(index_root, source, site_id, component)
  year_root <- file.path(component_root, format(month_start, "%Y"))
  pattern <- sprintf(
    "^%s_highres_%s_%s[0-9]{2}\\.tif$",
    component,
    site_id,
    format(month_start, "%Y%m")
  )
  sort(list.files(year_root, pattern = pattern, full.names = TRUE))
}

load_daily_component <- function(
  source,
  site_id,
  component,
  month_start,
  template
) {
  files <- find_component_files(source, site_id, component, month_start)
  if (length(files) == 0L) {
    return(list(
      values = matrix(
        NA_real_,
        nrow = terra::ncell(template),
        ncol = 0L
      ),
      files = character()
    ))
  }
  daily <- terra::project(
    terra::rast(files),
    template,
    method = "bilinear",
    threads = TRUE
  )
  list(values = terra::values(daily, mat = TRUE), files = files)
}

monthly_raster <- function(template, daily_values) {
  output <- template
  if (ncol(daily_values) == 0L) {
    terra::values(output) <- NA_real_
  } else {
    terra::values(output) <- apply(daily_values, 1, finite_median)
  }
  output
}

monthly_support <- function(valid_matrix) {
  if (ncol(valid_matrix) == 0L) {
    return(rep(FALSE, nrow(valid_matrix)))
  }
  rowSums(valid_matrix) > 0L
}

finite_fraction <- function(values) {
  if (length(values) == 0L) {
    return(NA_real_)
  }
  mean(is.finite(values))
}

align_daily_columns <- function(components, site_id, source, month_start) {
  counts <- vapply(components, function(item) ncol(item$values), integer(1))
  if (length(unique(counts)) != 1L) {
    stop(
      "Daily component counts differ for ",
      site_id,
      ", ",
      source,
      ", ",
      format(month_start, "%Y-%m"),
      ": ",
      paste(names(counts), counts, collapse = "; ")
    )
  }
  invisible(components)
}

gap_categories <- function(r_valid, t_valid, v_valid, d_valid) {
  r_month <- monthly_support(r_valid)
  t_month <- monthly_support(t_valid)
  v_month <- monthly_support(v_valid)
  d_month <- monthly_support(d_valid)
  same_day <- monthly_support(r_valid & t_valid & v_valid)
  gap <- !d_month
  categories <- rep(NA_character_, length(gap))
  for (pixel_index in which(gap)) {
    absent <- c(
      if (!r_month[[pixel_index]]) "rSMCI" else character(),
      if (!t_month[[pixel_index]]) "rTCI" else character(),
      if (!v_month[[pixel_index]]) "VCIlag" else character()
    )
    if (length(absent) > 0L) {
      categories[[pixel_index]] <- paste(absent, collapse = "+")
    } else if (!same_day[[pixel_index]]) {
      categories[[pixel_index]] <- "temporal_nonoverlap"
    } else {
      categories[[pixel_index]] <- "formula_or_storage"
    }
  }
  list(
    gap = gap,
    category = categories,
    r_month = r_month,
    t_month = t_month,
    v_month = v_month,
    d_month = d_month,
    same_day = same_day
  )
}

postprojection_reconstruction_diagnostic <- function(
  r_values,
  t_values,
  v_values,
  d_values
) {
  expected <- log(r_values * t_values / v_values + 1, base = 40)
  comparable <- is.finite(expected) & is.finite(d_values)
  max_error <- if (any(comparable)) {
    max(abs(expected[comparable] - d_values[comparable]))
  } else {
    NA_real_
  }
  valid_expected <- is.finite(expected)
  missing_output <- valid_expected & !is.finite(d_values)
  c(
    max_abs_error = max_error,
    expected_valid_output_missing_fraction = if (any(valid_expected)) {
      sum(missing_output) / sum(valid_expected)
    } else {
      NA_real_
    }
  )
}

audit_month <- function(
  event,
  month_start,
  source,
  template,
  common_components = NULL
) {
  if (is.null(common_components)) {
    common_components <- list(
      rsmci = load_daily_component(
        source,
        event$site_id,
        "rsmci",
        month_start,
        template
      ),
      rtci = load_daily_component(
        source,
        event$site_id,
        "rtci",
        month_start,
        template
      )
    )
  }
  components <- c(
    common_components,
    list(
      vci_lagged = load_daily_component(
        source,
        event$site_id,
        "vci_lagged",
        month_start,
        template
      ),
      smadi_log = load_daily_component(
        source,
        event$site_id,
        "smadi_log",
        month_start,
        template
      )
    )
  )
  align_daily_columns(components, event$site_id, source, month_start)
  r_values <- components$rsmci$values
  t_values <- components$rtci$values
  v_values <- components$vci_lagged$values
  d_values <- components$smadi_log$values
  r_valid <- is.finite(r_values)
  t_valid <- is.finite(t_values)
  v_valid <- is.finite(v_values)
  d_valid <- is.finite(d_values)
  gaps <- gap_categories(r_valid, t_valid, v_valid, d_valid)
  reconstruction <- postprojection_reconstruction_diagnostic(
    r_values,
    t_values,
    v_values,
    d_values
  )
  gap_count <- sum(gaps$gap)
  gap_denominator <- if (gap_count > 0L) gap_count else NA_real_

  coverage <- data.frame(
    site_id = event$site_id,
    source = source,
    month = format(month_start, "%Y-%m"),
    daily_raster_count = ncol(r_values),
    rsmci_pixel_day_finite_fraction = finite_fraction(r_values),
    rtci_pixel_day_finite_fraction = finite_fraction(t_values),
    vcilag_pixel_day_finite_fraction = finite_fraction(v_values),
    dsmadi_pixel_day_finite_fraction = finite_fraction(d_values),
    rsmci_monthly_finite_fraction = mean(gaps$r_month),
    rtci_monthly_finite_fraction = mean(gaps$t_month),
    vcilag_monthly_finite_fraction = mean(gaps$v_month),
    dsmadi_monthly_finite_fraction = mean(gaps$d_month),
    dsmadi_gap_pixel_count = gap_count,
    gap_including_rsmci_fraction = sum(gaps$gap & !gaps$r_month) /
      gap_denominator,
    gap_including_rtci_fraction = sum(gaps$gap & !gaps$t_month) /
      gap_denominator,
    gap_including_vcilag_fraction = sum(gaps$gap & !gaps$v_month) /
      gap_denominator,
    gap_temporal_nonoverlap_fraction = sum(
      gaps$gap &
        gaps$r_month &
        gaps$t_month &
        gaps$v_month &
        !gaps$same_day
    ) / gap_denominator,
    postprojection_reconstruction_max_abs_difference = unname(
      reconstruction[["max_abs_error"]]
    ),
    postprojection_components_valid_output_missing_fraction = unname(
      reconstruction[["expected_valid_output_missing_fraction"]]
    )
  )

  category_table <- table(gaps$category[gaps$gap], useNA = "no")
  if (length(category_table) == 0L) {
    category_rows <- data.frame(
      site_id = event$site_id,
      source = source,
      month = format(month_start, "%Y-%m"),
      category = "none",
      gap_pixel_count = 0L,
      gap_fraction = 0
    )
  } else {
    category_rows <- data.frame(
      site_id = event$site_id,
      source = source,
      month = format(month_start, "%Y-%m"),
      category = names(category_table),
      gap_pixel_count = as.integer(category_table),
      gap_fraction = as.numeric(category_table) / gap_count
    )
  }

  rasters <- lapply(
    components,
    function(component) monthly_raster(template, component$values)
  )
  list(
    coverage = coverage,
    categories = category_rows,
    rasters = rasters,
    components = components
  )
}

read_july_inventory <- function() {
  series_names <- c("modis_lst", "modis_ndvi", "viirs_ndvi")
  rows <- list()
  row_index <- 0L
  for (event_index in seq_len(nrow(events))) {
    event <- events[event_index, , drop = FALSE]
    month_end <- seq.Date(event$july_start, by = "1 month", length.out = 2L)[2] - 1
    for (series in series_names) {
      path <- file.path(
        inventory_root,
        "gapfill",
        sprintf("%s_%s_20150801_20240331.csv", series, event$site_id)
      )
      assert_file(path)
      inventory <- utils::read.csv(path, stringsAsFactors = FALSE)
      inventory$date <- as.Date(inventory$date)
      selected <- inventory[
        inventory$date >= event$july_start & inventory$date <= month_end,
        ,
        drop = FALSE
      ]
      row_index <- row_index + 1L
      rows[[row_index]] <- data.frame(
        site_id = event$site_id,
        month = format(event$july_start, "%Y-%m"),
        series = series,
        daily_record_count = nrow(selected),
        mean_raw_valid_fraction = mean(
          selected$raw_valid_fraction,
          na.rm = TRUE
        ),
        mean_sg_filled_valid_fraction = mean(
          selected$filled_valid_fraction,
          na.rm = TRUE
        ),
        minimum_sg_filled_valid_fraction = min(
          selected$filled_valid_fraction,
          na.rm = TRUE
        )
      )
    }
  }
  do.call(rbind, rows)
}

raster_color_image <- function(raster) {
  values <- terra::as.matrix(raster, wide = TRUE)
  color_index <- as.integer(
    round((values - INDEX_MIN) / (INDEX_MAX - INDEX_MIN) *
      (length(INDEX_PALETTE) - 1L))
  ) + 1L
  color_index <- pmin(pmax(color_index, 1L), length(INDEX_PALETTE))
  colors <- matrix(
    INDEX_PALETTE[color_index],
    nrow = nrow(values),
    ncol = ncol(values)
  )
  colors[!is.finite(values)] <- COL_MISSING
  grDevices::as.raster(colors)
}

true_colour_raster_image <- function(raster) {
  channels <- lapply(
    seq_len(3L),
    function(layer_index) {
      values <- terra::as.matrix(raster[[layer_index]], wide = TRUE)
      finite <- values[is.finite(values)]
      limits <- if (length(finite) > 0L) {
        stats::quantile(finite, c(0.02, 0.98), na.rm = TRUE, names = FALSE)
      } else {
        c(0, 1)
      }
      if (!is.finite(diff(limits)) || diff(limits) <= 0) {
        limits <- c(min(finite), max(finite) + .Machine$double.eps)
      }
      pmin(pmax((values - limits[[1]]) / diff(limits), 0), 1)^0.85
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
    cex = 1.15,
    lwd = 2.8,
    col = "#FFFFFF"
  )
  graphics::points(
    tower_xy[[1]],
    tower_xy[[2]],
    pch = 3,
    cex = 1.05,
    lwd = 1.35,
    col = "#000000"
  )
}

draw_chip <- function(raster, tower_xy, coverage, true_colour = FALSE) {
  graphics::par(family = "Arial", mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i")
  graphics::plot.new()
  graphics::plot.window(
    xlim = c(terra::xmin(raster), terra::xmax(raster)),
    ylim = c(terra::ymin(raster), terra::ymax(raster)),
    xaxs = "i",
    yaxs = "i"
  )
  image <- if (true_colour) {
    true_colour_raster_image(raster)
  } else {
    raster_color_image(raster)
  }
  graphics::rasterImage(
    image,
    terra::xmin(raster),
    terra::ymin(raster),
    terra::xmax(raster),
    terra::ymax(raster),
    interpolate = FALSE
  )
  draw_tower_marker(tower_xy)
  if (!true_colour) {
    label <- sprintf("finite %.1f%%", 100 * coverage)
    x_range <- terra::xmax(raster) - terra::xmin(raster)
    y_range <- terra::ymax(raster) - terra::ymin(raster)
    x <- terra::xmin(raster) + 0.025 * x_range
    y <- terra::ymin(raster) + 0.035 * y_range
    graphics::text(
      x,
      y,
      label,
      adj = c(0, 0),
      family = "Arial",
      cex = 0.70,
      col = "#111111"
    )
  }
  graphics::box(col = "#4A4A4A", lwd = 0.7)
}

draw_header <- function(label) {
  graphics::par(family = "Arial", mar = c(0, 0, 0, 0))
  graphics::plot.new()
  graphics::text(0.5, 0.35, label, cex = 1.12, font = 2)
}

draw_row_label <- function(site_id, month_start) {
  graphics::par(family = "Arial", mar = c(0, 0, 0, 0))
  graphics::plot.new()
  graphics::text(
    0.98,
    0.5,
    sprintf("%s\nJuly %s", site_id, format(month_start, "%Y")),
    adj = c(1, 0.5),
    cex = 1.16,
    font = 2
  )
}

draw_colorbar <- function() {
  graphics::par(family = "Arial", mar = c(2.6, 2.2, 0.2, 2.2))
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  breaks <- seq(0, 1, length.out = length(INDEX_PALETTE) + 1L)
  for (color_index in seq_along(INDEX_PALETTE)) {
    graphics::rect(
      breaks[[color_index]],
      0.42,
      breaks[[color_index + 1L]],
      0.78,
      col = INDEX_PALETTE[[color_index]],
      border = NA
    )
  }
  graphics::rect(0, 0.42, 1, 0.78, border = "#333333", lwd = 0.6)
  graphics::axis(
    1,
    at = seq(0, 1, by = 0.25),
    labels = format(seq(0, 1, by = 0.25), nsmall = 2),
    cex.axis = 0.9,
    line = -0.15,
    tck = -0.20
  )
  graphics::mtext(
    sprintf(
      "Index value: monthly median of daily values; gray = no finite daily value; VCIlag uses NDVI at t + %d days",
      NDVI_LAG_D
    ),
    side = 1,
    line = 1.55,
    cex = 0.88
  )
}

draw_figure <- function(july_products, coverage_table) {
  headers <- c(
    "rSMCI",
    "rTCI",
    "VCIlag\nMODIS",
    "dSMADI\nMODIS",
    "VCIlag\nVIIRS",
    "dSMADI\nVIIRS",
    "Landsat 8/9\ntrue-colour"
  )
  layout_matrix <- rbind(
    c(0L, seq_len(7L)),
    c(8L, 9L:15L),
    c(16L, 17L:23L),
    c(24L, 25L:31L),
    c(0L, rep(32L, 6L), 0L)
  )
  graphics::layout(
    layout_matrix,
    widths = c(1.15, rep(1, 7L)),
    heights = c(0.25, rep(1, 3L), 0.32)
  )
  for (header in headers) {
    draw_header(header)
  }
  for (event_index in seq_len(nrow(events))) {
    event <- events[event_index, , drop = FALSE]
    product <- july_products[[event$site_id]]
    draw_row_label(event$site_id, event$july_start)
    coverage <- coverage_table[
      coverage_table$site_id == event$site_id &
        coverage_table$month == format(event$july_start, "%Y-%m"),
      ,
      drop = FALSE
    ]
    modis <- coverage[coverage$source == "modis", , drop = FALSE]
    viirs <- coverage[coverage$source == "viirs", , drop = FALSE]
    draw_chip(
      product$common$rsmci,
      product$tower_xy,
      modis$rsmci_monthly_finite_fraction
    )
    draw_chip(
      product$common$rtci,
      product$tower_xy,
      modis$rtci_monthly_finite_fraction
    )
    draw_chip(
      product$modis$vci_lagged,
      product$tower_xy,
      modis$vcilag_monthly_finite_fraction
    )
    draw_chip(
      product$modis$smadi_log,
      product$tower_xy,
      modis$dsmadi_monthly_finite_fraction
    )
    draw_chip(
      product$viirs$vci_lagged,
      product$tower_xy,
      viirs$vcilag_monthly_finite_fraction
    )
    draw_chip(
      product$viirs$smadi_log,
      product$tower_xy,
      viirs$dsmadi_monthly_finite_fraction
    )
    draw_chip(
      product$true_colour,
      product$tower_xy,
      coverage = 1,
      true_colour = TRUE
    )
  }
  draw_colorbar()
}

render_outputs <- function(july_products, coverage_table) {
  dir.create(figure_root, recursive = TRUE, showWarnings = FALSE)
  grDevices::png(
    paste0(output_base, ".png"),
    width = 5400,
    height = 2420,
    res = 360,
    type = "cairo",
    bg = "white"
  )
  tryCatch(
    draw_figure(july_products, coverage_table),
    finally = grDevices::dev.off()
  )
  grDevices::cairo_pdf(
    paste0(output_base, ".pdf"),
    width = 15,
    height = 6.72,
    family = "Arial"
  )
  tryCatch(
    draw_figure(july_products, coverage_table),
    finally = grDevices::dev.off()
  )
}

main <- function() {
  assert_file(site_path)
  assert_file(window_path)
  dir.create(audit_root, recursive = TRUE, showWarnings = FALSE)
  site_table <- utils::read.csv(site_path, stringsAsFactors = FALSE)
  window_table <- utils::read.csv(window_path, stringsAsFactors = FALSE)
  coverage_rows <- list()
  category_rows <- list()
  equivalence_rows <- list()
  july_products <- list()
  coverage_index <- 0L
  category_index <- 0L
  equivalence_index <- 0L

  for (event_index in seq_len(nrow(events))) {
    event <- events[event_index, , drop = FALSE]
    site <- site_table[site_table$site_id == event$site_id, , drop = FALSE]
    window <- window_table[
      window_table$site_id == event$site_id,
      ,
      drop = FALSE
    ]
    if (nrow(site) != 1L || nrow(window) != 1L) {
      stop("Expected one site and one spatial-window row for ", event$site_id)
    }
    grid <- make_site_grid(site, window, event$utm_epsg)
    months <- month_sequence(event$event_start, event$event_end)
    message("Auditing ", event$site_id, " (", length(months), " months)...")
    for (month_index in seq_along(months)) {
      month_start <- months[[month_index]]
      common <- list(
        rsmci = load_daily_component(
          "modis",
          event$site_id,
          "rsmci",
          month_start,
          grid$template
        ),
        rtci = load_daily_component(
          "modis",
          event$site_id,
          "rtci",
          month_start,
          grid$template
        )
      )
      month_results <- list()
      for (source in c("modis", "viirs")) {
        result <- audit_month(
          event,
          month_start,
          source,
          grid$template,
          common_components = common
        )
        month_results[[source]] <- result
        coverage_index <- coverage_index + 1L
        coverage_rows[[coverage_index]] <- result$coverage
        category_index <- category_index + 1L
        category_rows[[category_index]] <- result$categories
      }

      if (month_start == event$july_start) {
        viirs_common <- list(
          rsmci = load_daily_component(
            "viirs",
            event$site_id,
            "rsmci",
            month_start,
            grid$template
          ),
          rtci = load_daily_component(
            "viirs",
            event$site_id,
            "rtci",
            month_start,
            grid$template
          )
        )
        for (component in c("rsmci", "rtci")) {
          modis_values <- common[[component]]$values
          viirs_values <- viirs_common[[component]]$values
          comparable <- is.finite(modis_values) & is.finite(viirs_values)
          equivalence_index <- equivalence_index + 1L
          equivalence_rows[[equivalence_index]] <- data.frame(
            site_id = event$site_id,
            month = format(month_start, "%Y-%m"),
            component = component,
            identical_finite_masks = identical(
              is.finite(modis_values),
              is.finite(viirs_values)
            ),
            maximum_absolute_difference = if (any(comparable)) {
              max(abs(modis_values[comparable] - viirs_values[comparable]))
            } else {
              NA_real_
            }
          )
        }
        true_colour_path <- file.path(
          true_colour_root,
          sprintf(
            "landsat89_true_colour_%s_%s_%s.tif",
            event$site_id,
            format(event$july_start, "%Y%m%d"),
            format(
              seq.Date(event$july_start, by = "1 month", length.out = 2L)[2] - 1,
              "%Y%m%d"
            )
          )
        )
        assert_file(true_colour_path)
        true_colour <- terra::rast(true_colour_path)
        true_colour <- terra::project(
          true_colour,
          grid$template,
          method = "bilinear",
          threads = TRUE
        )
        july_products[[event$site_id]] <- list(
          tower_xy = grid$tower_xy,
          common = list(
            rsmci = month_results$modis$rasters$rsmci,
            rtci = month_results$modis$rasters$rtci
          ),
          modis = month_results$modis$rasters,
          viirs = month_results$viirs$rasters,
          true_colour = true_colour
        )
      }
    }
  }

  coverage_table <- do.call(rbind, coverage_rows)
  category_table <- do.call(rbind, category_rows)
  equivalence_table <- do.call(rbind, equivalence_rows)
  july_table <- coverage_table[
    paste(coverage_table$site_id, coverage_table$month) %in%
      paste(events$site_id, format(events$july_start, "%Y-%m")),
    ,
    drop = FALSE
  ]
  inventory_table <- read_july_inventory()
  utils::write.csv(coverage_table, coverage_path, row.names = FALSE)
  utils::write.csv(category_table, gap_path, row.names = FALSE)
  utils::write.csv(july_table, july_path, row.names = FALSE)
  utils::write.csv(equivalence_table, equivalence_path, row.names = FALSE)
  utils::write.csv(inventory_table, inventory_path, row.names = FALSE)
  render_outputs(july_products, coverage_table)
  message("Wrote: ", paste0(output_base, ".png"))
  message("Wrote: ", paste0(output_base, ".pdf"))
  message("Wrote: ", coverage_path)
  message("Wrote: ", gap_path)
  message("Wrote: ", july_path)
  message("Wrote: ", equivalence_path)
  message("Wrote: ", inventory_path)
}

main()
