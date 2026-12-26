#!/usr/bin/env Rscript
# Script: 10_plot_transferability.R
# Objective: Plot SMADI agreement across flux-footprint, 5 km, and 100 m scales plus optional ESI-like diagnostics.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-06-20
# Last updated: 2026-08-25
# Inputs: Evaluation CSV tables and daily moderate/default-gapfilled high-resolution SMADI and condition-index rasters.
# Outputs: 300 dpi PNG figures under the configured global transferability figure directory.
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/10_plot_transferability.R --ndvi-source modis --plot all
# Dependencies: R packages yaml and terra; Arial font

global_root <- "/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability"
source(file.path(global_root, "global_helpers.R"))

method_colors <- c(
  scale_5km  = "#0072B2",
  scale_100m = "#D55E00",
  footprint  = "#777777"
)

open_png <- function(path, width, height) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  grDevices::png(
    path,
    width = width,
    height = height,
    res = 300,
    type = "cairo",
    family = "Arial"
  )
}

format_metric <- function(metrics, site_id, comparison) {
  selected <- metrics[
    metrics$site_id == site_id & metrics$comparison == comparison,
    ,
    drop = FALSE
  ]
  labels <- c(
    footprint_vs_5km  = "Footprint vs 5 km",
    footprint_vs_100m = "Footprint vs 100 m",
    `5km_vs_100m`     = "5 km vs 100 m"
  )
  label <- unname(labels[[comparison]])
  if (nrow(selected) != 1 || !is.finite(selected$correlation)) {
    return(sprintf("%s: R = NA", label))
  }
  sprintf(
    "%s: R = %.2f (N = %d)",
    label,
    selected$correlation,
    selected$n
  )
}

plot_time_series <- function(weekly, metrics, output_path, site_ids) {
  open_png(output_path, width = 3600, height = 2400)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::layout(matrix(seq_along(site_ids), ncol = 1))
  graphics::par(
    family = "Arial",
    mar = c(3.2, 4.2, 1.4, 1.0),
    mgp = c(2.4, 0.7, 0)
  )
  for (index in seq_along(site_ids)) {
    site_id <- site_ids[[index]]
    selected <- weekly[weekly$site_id == site_id, , drop = FALSE]
    selected$week <- as.Date(selected$week)
    graphics::plot(
      selected$week,
      selected$tower_smadi,
      type = "h",
      col = method_colors[["footprint"]],
      lwd = 2,
      ylim = c(0, 1),
      xlab = if (index == length(site_ids)) "Week" else "",
      ylab = "SMADI",
      main = sprintf("(%s) %s", letters[[index]], site_id),
      font.main = 1
    )
    graphics::lines(
      selected$week,
      selected$moderate_smadi,
      col = method_colors[["scale_5km"]],
      lwd = 2
    )
    graphics::points(
      selected$week,
      selected$moderate_smadi,
      col = method_colors[["scale_5km"]],
      pch = 16,
      cex = 0.45
    )
    graphics::lines(
      selected$week,
      selected$highres_smadi,
      col = method_colors[["scale_100m"]],
      lwd = 2
    )
    graphics::points(
      selected$week,
      selected$highres_smadi,
      col = method_colors[["scale_100m"]],
      pch = 16,
      cex = 0.45
    )
    graphics::legend(
      "topright",
      legend = c(
        format_metric(metrics, site_id, "footprint_vs_5km"),
        format_metric(metrics, site_id, "footprint_vs_100m"),
        format_metric(metrics, site_id, "5km_vs_100m"),
        "Flux-footprint SMADI"
      ),
      col = c(
        method_colors[["scale_5km"]],
        method_colors[["scale_100m"]],
        "#000000",
        method_colors[["footprint"]]
      ),
      lty = c(1, 1, NA, NA),
      pch = c(16, 16, NA, 15),
      bty = "n",
      cex = 0.82
    )
  }
  invisible(output_path)
}

select_event_months <- function(weekly, site_id, count = 3) {
  selected <- weekly[weekly$site_id == site_id, , drop = FALSE]
  selected$week <- as.Date(selected$week)
  selected$event_month <- format(selected$week, "%Y-%m")
  medians <- stats::aggregate(
    selected$tower_smadi,
    list(event_month = selected$event_month),
    finite_median
  )
  medians <- medians[is.finite(medians$x), , drop = FALSE]
  medians <- medians[order(-medians$x, medians$event_month), , drop = FALSE]
  utils::head(medians$event_month, count)
}

monthly_raster <- function(root, month) {
  pattern <- sprintf("%s[0-9]{2}.*\\.tif$", gsub("-", "", month))
  files <- list.files(
    root,
    pattern = pattern,
    recursive = TRUE,
    full.names = TRUE
  )
  if (length(files) == 0) {
    return(NULL)
  }
  stack <- terra::rast(files)
  if (terra::nlyr(stack) == 1) {
    return(stack[[1]])
  }
  terra::app(stack, finite_median)
}

spatial_roots <- function(config, ndvi_source, site_id) {
  base_moderate <- file.path(
    config$paths$scratch_root, "indices", "moderate",
    ndvi_source, site_id
  )
  base_highres <- file.path(
    config$paths$scratch_root, "indices", "highres",
    config$indices$highres_fusion_variant,
    ndvi_source, site_id
  )
  list(
    "SMADI (5 km)" = file.path(base_moderate, "smadi_log"),
    "SMADI (100 m)" = file.path(base_highres, "smadi_log"),
    "rSMCI" = file.path(base_highres, "rsmci"),
    "rTCI" = file.path(base_highres, "rtci"),
    "VCI(+14 d)" = file.path(base_highres, "vci_lagged")
  )
}

plot_spatial_panels <- function(
  weekly,
  config,
  ndvi_source,
  output_path,
  site_ids
) {
  variables_per_month <- 5
  event_count <- 3
  columns <- variables_per_month * event_count
  open_png(output_path, width = 9000, height = 2400)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::layout(
    matrix(seq_len(length(site_ids) * columns), nrow = length(site_ids), byrow = TRUE)
  )
  graphics::par(
    family = "Arial",
    mar = c(0.2, 0.2, 1.7, 0.2),
    oma = c(0.5, 0.5, 1.0, 0.5)
  )
  palette <- grDevices::hcl.colors(64, palette = "YlOrRd")
  for (site_index in seq_along(site_ids)) {
    site_id <- site_ids[[site_index]]
    months <- select_event_months(weekly, site_id, event_count)
    roots <- spatial_roots(config, ndvi_source, site_id)
    for (month in months) {
      for (variable in names(roots)) {
        raster <- monthly_raster(roots[[variable]], month)
        title <- sprintf("%s\n%s", month, variable)
        if (is.null(raster)) {
          graphics::plot.new()
          graphics::title(main = title, cex.main = 0.75, font.main = 1)
          graphics::text(0.5, 0.5, "No data", cex = 0.7)
        } else {
          terra::plot(
            raster,
            col = palette,
            range = c(0, 1),
            axes = FALSE,
            legend = FALSE,
            main = title,
            cex.main = 0.75
          )
        }
        if (month == months[[1]] && variable == names(roots)[[1]]) {
          graphics::mtext(site_id, side = 2, line = -0.8, cex = 0.9)
        }
      }
    }
  }
  graphics::mtext(
    sprintf("Monthly transferability diagnostics (%s NDVI)", ndvi_source),
    side = 3,
    outer = TRUE,
    line = 0,
    family = "Arial"
  )
  invisible(output_path)
}

plot_esi_like <- function(weekly, output_path, site_ids) {
  if (!any(is.finite(weekly$esi_like_pt))) {
    message("Skipping ESI-like figure: no finite esi_like_pt values.")
    return(invisible(FALSE))
  }
  open_png(output_path, width = 3600, height = 2400)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::layout(matrix(seq_along(site_ids), ncol = 1))
  graphics::par(family = "Arial", mar = c(3.2, 4.2, 1.4, 4.2))
  for (index in seq_along(site_ids)) {
    site_id <- site_ids[[index]]
    selected <- weekly[weekly$site_id == site_id, , drop = FALSE]
    selected$week <- as.Date(selected$week)
    energy_values <- c(selected$actual_le, selected$pet_latent_heat_pt)
    energy_values <- energy_values[is.finite(energy_values)]
    esi_values <- selected$esi_like_pt[is.finite(selected$esi_like_pt)]
    if (length(energy_values) == 0 && length(esi_values) == 0) {
      graphics::plot.new()
      graphics::title(
        main = sprintf("(%s) %s", letters[[index]], site_id),
        font.main = 1
      )
      graphics::text(0.5, 0.5, "No finite ESI-like inputs")
      next
    }
    energy_range <- if (length(energy_values) > 0) {
      range(energy_values)
    } else {
      c(0, 1)
    }
    esi_upper <- if (length(esi_values) > 0) {
      max(2, esi_values)
    } else {
      2
    }
    graphics::plot(
      selected$week,
      selected$actual_le,
      type = "l",
      col = "#009E73",
      lwd = 2,
      ylim = energy_range,
      xlab = if (index == length(site_ids)) "Week" else "",
      ylab = expression("Latent heat flux (W " * m^-2 * ")"),
      main = sprintf("(%s) %s", letters[[index]], site_id),
      font.main = 1
    )
    graphics::lines(
      selected$week,
      selected$pet_latent_heat_pt,
      col = "#E69F00",
      lwd = 2
    )
    graphics::par(new = TRUE)
    graphics::plot(
      selected$week,
      selected$esi_like_pt,
      type = "l",
      col = "#CC79A7",
      lwd = 1.5,
      axes = FALSE,
      xlab = "",
      ylab = "",
      ylim = c(0, esi_upper)
    )
    graphics::axis(4)
    graphics::mtext("ESI-like ratio", side = 4, line = 2.5)
    graphics::legend(
      "topright",
      legend = c("Actual LE", "Priestley-Taylor PET", "ESI-like"),
      col = c("#009E73", "#E69F00", "#CC79A7"),
      lty = 1,
      lwd = c(2, 2, 1.5),
      bty = "n",
      cex = 0.8
    )
  }
  invisible(TRUE)
}

run_plots <- function(arguments = commandArgs(trailingOnly = TRUE)) {
  args <- parse_cli_args(
    arguments,
    defaults = list(ndvi_source = "modis", plot = "all")
  )
  if (!args$ndvi_source %in% c("modis", "viirs")) {
    stop("--ndvi-source must be modis or viirs.")
  }
  if (!args$plot %in% c("time-series", "spatial", "esi", "all")) {
    stop("--plot must be time-series, spatial, esi, or all.")
  }
  config <- read_workflow_config(file.path(global_root, "workflow_config.yaml"))
  evaluation_root <- file.path(
    config$paths$result_root, "evaluation", args$ndvi_source
  )
  weekly <- utils::read.csv(
    file.path(evaluation_root, "weekly_matched.csv"),
    stringsAsFactors = FALSE
  )
  metrics <- utils::read.csv(
    file.path(evaluation_root, "metrics_by_site.csv"),
    stringsAsFactors = FALSE
  )
  site_ids <- read_sites(config$paths$source_site_csv)$site_id
  if (args$plot %in% c("time-series", "all")) {
    plot_time_series(
      weekly,
      metrics,
      file.path(
        config$paths$figure_root,
        sprintf("smadi_transferability_%s.png", args$ndvi_source)
      ),
      site_ids
    )
  }
  if (args$plot %in% c("spatial", "all")) {
    if (!requireNamespace("terra", quietly = TRUE)) {
      stop("The terra package is required for spatial panels.")
    }
    plot_spatial_panels(
      weekly,
      config,
      args$ndvi_source,
      file.path(
        config$paths$figure_root,
        sprintf("smadi_spatial_events_%s.png", args$ndvi_source)
      ),
      site_ids
    )
  }
  if (args$plot %in% c("esi", "all")) {
    plot_esi_like(
      weekly,
      file.path(
        config$paths$figure_root,
        sprintf("esi_like_pt_%s.png", args$ndvi_source)
      ),
      site_ids
    )
  }
  invisible(0)
}

if (sys.nframe() == 0) {
  status <- tryCatch(
    run_plots(),
    error = function(error) {
      message("ERROR: ", conditionMessage(error))
      2
    }
  )
  quit(status = status)
}
