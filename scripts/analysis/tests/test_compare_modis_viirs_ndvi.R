#!/usr/bin/env Rscript
# Script: test_compare_modis_viirs_ndvi.R
# Objective: Verify MODIS-VIIRS metric definitions with deterministic paired values.
# Author: Yi Yu
# Created: 2026-06-20
# Last updated: 2026-08-25
# Inputs: MODIS-VIIRS processing script and standalone figure scripts.
# Outputs: R exit status and a success message.
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/tests/test_compare_modis_viirs_ndvi.R
# Dependencies: Base R and R packages terra, ggsci, and vioplot

processing_script <- "/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/analytic_scripts/8_compare_modis_viirs_ndvi.R"
scatter_script <- file.path(
  "/g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au",
  "fig_a6_modis_viirs_scatterplot.R"
)
annual_difference_script <- file.path(
  "/g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au",
  "fig_a7_modis_viirs_annual_difference.R"
)

stopifnot(file.exists(scatter_script))
stopifnot(file.exists(annual_difference_script))

processing_lines <- readLines(processing_script)
stopifnot(!any(grepl("^plot_scatter <- function", processing_lines)))
stopifnot(!any(grepl("^plot_annual_difference <- function", processing_lines)))
stopifnot(!any(grepl("fig_19_modis_viirs_scatterplot\\.R", processing_lines)))
stopifnot(!any(grepl("fig_20_modis_viirs_annual_difference\\.R", processing_lines)))
stopifnot(any(grepl("fig_a6_modis_viirs_scatterplot\\.R", processing_lines)))
stopifnot(any(grepl("fig_a7_modis_viirs_annual_difference\\.R", processing_lines)))

annual_difference_lines <- readLines(annual_difference_script)
stopifnot(any(grepl("vioplot::vioplot", annual_difference_lines, fixed = TRUE)))
stopifnot(!any(grepl("draw_density_violin", annual_difference_lines, fixed = TRUE)))

scatter_env <- new.env(parent = globalenv())
sys.source(scatter_script, envir = scatter_env)
stopifnot(exists(
  "plot_modis_viirs_tower_scatterplot",
  envir = scatter_env,
  inherits = FALSE
))

annual_difference_env <- new.env(parent = globalenv())
sys.source(annual_difference_script, envir = annual_difference_env)
stopifnot(exists(
  "plot_modis_viirs_annual_difference",
  envir = annual_difference_env,
  inherits = FALSE
))
stopifnot(exists(
  "prepare_modis_viirs_annual_violin_data",
  envir = annual_difference_env,
  inherits = FALSE
))
stopifnot(exists(
  "annual_difference_plot_settings",
  envir = annual_difference_env,
  inherits = FALSE
))
stopifnot(exists(
  "annual_panel_layout",
  envir = annual_difference_env,
  inherits = FALSE
))
stopifnot(exists(
  "annual_site_trend_metrics",
  envir = annual_difference_env,
  inherits = FALSE
))
stopifnot(exists(
  "annual_metric_label",
  envir = annual_difference_env,
  inherits = FALSE
))
stopifnot(!exists(
  "draw_spaced_year_axis",
  envir = annual_difference_env,
  inherits = FALSE
))

env <- new.env(parent = globalenv())
sys.source(
  processing_script,
  envir = env
)

data_df <- data.frame(
  modis_ndvi = c(0.2, 0.4, 0.6),
  viirs_ndvi = c(0.3, 0.3, 0.7)
)
data_df$delta_ndvi <- data_df$modis_ndvi - data_df$viirs_ndvi
metrics <- env$calculate_metrics(data_df)

stopifnot(metrics$n == 3)
stopifnot(
  isTRUE(all.equal(metrics$bias, mean(c(-0.1, 0.1, -0.1))))
)
stopifnot(isTRUE(all.equal(metrics$median_bias, -0.1)))
stopifnot(
  isTRUE(all.equal(metrics$ubrmse, sd(c(-0.1, 0.1, -0.1))))
)
stopifnot(
  isTRUE(
    all.equal(
      metrics$rmse,
      sqrt(mean(c(-0.1, 0.1, -0.1)^2))
    )
  )
)
stopifnot(
  isTRUE(
    all.equal(
      metrics$correlation,
      cor(data_df$modis_ndvi, data_df$viirs_ndvi)
    )
  )
)

axis_labels <- scatter_env$comparison_axis_labels()
stopifnot(is.na(axis_labels$x))
stopifnot(is.na(axis_labels$y))
stopifnot(axis_labels$difference == "MODIS NDVI - VIIRS NDVI")

plot_colours <- scatter_env$comparison_colours()
stopifnot(plot_colours$scatter_fill == plot_colours$scicol[2])
stopifnot(
  identical(
    names(annual_difference_env$highlight_site_colours()),
    c("CPR", "RIG", "WHR", "YNC")
  )
)
stopifnot(
  annual_difference_env$highlight_site_colours()[["CPR"]] ==
    annual_difference_env$annual_difference_colours()$scicol[1]
)
annual_plot_settings <- annual_difference_env$annual_difference_plot_settings()
stopifnot(annual_plot_settings$axis_cex >= 3.6)
stopifnot(annual_plot_settings$label_cex >= 3.4)
stopifnot(annual_plot_settings$panel_label_cex >= 3)
stopifnot(annual_plot_settings$metric_cex >= 2.5)
stopifnot(annual_plot_settings$jitter_cex > 2.5)
stopifnot(annual_plot_settings$violin_wex >= 0.35)
stopifnot(annual_plot_settings$violin_lwd >= 2)
stopifnot(length(annual_plot_settings$mgp) == 3L)
stopifnot(annual_plot_settings$mgp[2] >= 2.5)
annual_axis_labels <- annual_difference_env$annual_difference_axis_labels()
stopifnot(is.na(annual_axis_labels$x))
stopifnot(is.na(annual_axis_labels$y))
panel_layout <- annual_difference_env$annual_panel_layout()
stopifnot(nrow(panel_layout) == 2L)
stopifnot(ncol(panel_layout) == 2L)
stopifnot(any(grepl('text.col = "black"', annual_difference_lines, fixed = TRUE)))
stopifnot(any(grepl('"bottom"', annual_difference_lines, fixed = TRUE)))
stopifnot(!any(grepl("axis_labels\\$x", annual_difference_lines)))
stopifnot(!any(grepl("mtext\\(", annual_difference_lines)))
stopifnot(any(grepl("axis\\(", annual_difference_lines)))
stopifnot(any(grepl("labels = plot_years", annual_difference_lines, fixed = TRUE)))

empty_metrics <- env$calculate_metrics(
  data.frame(
    modis_ndvi = NA_real_,
    viirs_ndvi = NA_real_,
    delta_ndvi = NA_real_
  )
)
stopifnot(empty_metrics$n == 0L)
stopifnot(is.na(empty_metrics$bias))

grouped_df <- rbind(
  transform(data_df, sitename = "SiteA", siteid = "AAA"),
  transform(data_df, sitename = "SiteB", siteid = "BBB")
)
grouped_metrics <- env$summarise_groups(
  grouped_df,
  c("sitename", "siteid")
)
stopifnot(nrow(grouped_metrics) == 2L)
stopifnot(all(grouped_metrics$n == 3L))

outlier_delta <- c(
  -0.020,
  -0.015,
  -0.010,
  -0.005,
  0.000,
  0.005,
  0.010,
  0.015,
  0.450
)
outlier_daily <- data.frame(
  date       = as.Date("2020-01-01") + seq_along(outlier_delta),
  year       = 2020,
  sitename   = "Synthetic",
  siteid     = "SYN",
  modis_ndvi = 0.5 + outlier_delta,
  viirs_ndvi = 0.5,
  delta_ndvi = outlier_delta
)
flagged_daily <- env$flag_scatter_outliers(outlier_daily)
stopifnot(sum(flagged_daily$scatter_outlier) == 1L)
stopifnot(flagged_daily$scatter_outlier[which.max(flagged_daily$delta_ndvi)])

scatter_inputs <- env$prepare_scatter_plot_inputs(outlier_daily)
stopifnot(nrow(scatter_inputs$daily_df) == nrow(outlier_daily) - 1L)
stopifnot(scatter_inputs$metrics$n == nrow(outlier_daily) - 1L)
stopifnot(scatter_inputs$metrics$total_n == nrow(outlier_daily))
stopifnot(scatter_inputs$metrics$outlier_n == 1L)
stopifnot(
  env$scatter_legend_n_label(scatter_inputs$metrics) ==
    as.character(nrow(outlier_daily) - 1L)
)

annual_violin_input <- rbind(
  synthetic_annual_row <- data.frame(
    date       = as.Date("2020-01-01") + seq_len(8),
    year       = 2020,
    sitename   = "Calperum",
    siteid     = "CPR",
    delta_ndvi = c(
      -0.03,
      -0.02,
      -0.01,
      0.00,
      0.01,
      0.02,
      0.03,
      0.50
    )
  ),
  transform(synthetic_annual_row, siteid = "RIG", sitename = "Ridgefield"),
  transform(synthetic_annual_row, siteid = "WHR", sitename = "Whroo"),
  transform(synthetic_annual_row, siteid = "YNC", sitename = "Yanco"),
  transform(synthetic_annual_row, siteid = "OTH", sitename = "Other"),
  transform(synthetic_annual_row, siteid = "CPR", delta_ndvi = NA_real_)
)
annual_violin_data <- annual_difference_env$prepare_modis_viirs_annual_violin_data(
  annual_violin_input
)
annual_violin_data_unfiltered <- annual_difference_env$prepare_modis_viirs_annual_violin_data(
  annual_violin_input,
  filter_outliers = FALSE
)
stopifnot(all(annual_violin_data$siteid %in% c("CPR", "RIG", "WHR", "YNC")))
stopifnot(!any(is.na(annual_violin_data$delta_ndvi)))
stopifnot(nrow(annual_violin_data) == 4L * (nrow(synthetic_annual_row) - 1L))
stopifnot(nrow(annual_violin_data_unfiltered) == 4L * nrow(synthetic_annual_row))
stopifnot(!any(annual_violin_data$delta_ndvi == 0.50))
stopifnot(
  identical(
    levels(annual_violin_data$siteid),
    c("CPR", "RIG", "WHR", "YNC")
  )
)
trend_input <- data.frame(
  year       = rep(2016:2023, each = 4),
  siteid     = "CPR",
  delta_ndvi = rep(seq(-0.04, 0.03, length.out = 8), each = 4)
)
trend_metrics <- annual_difference_env$annual_site_trend_metrics(trend_input)
stopifnot(is.finite(trend_metrics$slope))
stopifnot(trend_metrics$slope > 0)
stopifnot(is.finite(trend_metrics$p_value))
stopifnot(is.finite(trend_metrics$r_squared))
stopifnot(trend_metrics$n == nrow(trend_input))
metric_label <- annual_difference_env$annual_metric_label(trend_metrics)
metric_label_text <- paste(deparse(metric_label), collapse = "")
metric_label_compact <- gsub("[[:space:]]+", "", metric_label_text)
stopifnot(is.expression(metric_label))
stopifnot(grepl("slope", metric_label_text))
stopifnot(grepl("p", metric_label_text))
stopifnot(grepl("R", metric_label_text))
stopifnot(grepl("yr^{-1}", metric_label_compact, fixed = TRUE))
stopifnot(grepl("R^2", metric_label_compact, fixed = TRUE))
stopifnot(!grepl("²", metric_label_text, fixed = TRUE))
stopifnot(grepl("italic(p)<0.001", metric_label_compact, fixed = TRUE))
stopifnot(!grepl('"p < 0.001"', metric_label_text, fixed = TRUE))
stopifnot(!grepl("p = <", metric_label_text, fixed = TRUE))
non_significant_trend_metrics <- trend_metrics
non_significant_trend_metrics$p_value <- 0.651
non_significant_metric_label <- annual_difference_env$annual_metric_label(
  non_significant_trend_metrics
)
non_significant_metric_label_text <- paste(
  deparse(non_significant_metric_label),
  collapse = ""
)
non_significant_metric_label_compact <- gsub(
  "[[:space:]]+",
  "",
  non_significant_metric_label_text
)
stopifnot(grepl(
  'italic(p)=="0.651"',
  non_significant_metric_label_compact,
  fixed = TRUE
))

temporary_inventory_file <- tempfile(fileext = ".tif")
invisible(file.create(temporary_inventory_file))
complete_inventory <- data.frame(
  date = c("2023-01-01", "2023-01-02"),
  siteid = c("YNC", "YNC"),
  path = c(
    temporary_inventory_file,
    temporary_inventory_file
  ),
  status = c("downloaded", "skipped_valid")
)
stopifnot(
  env$validate_inventory(
    complete_inventory,
    expected_rows = 2L
  )
)
failed_inventory <- complete_inventory
failed_inventory$status[2] <- "failed"
failure_detected <- tryCatch(
  {
    env$validate_inventory(
      failed_inventory,
      expected_rows = 2L
    )
    FALSE
  },
  error = function(error) {
    TRUE
  }
)
stopifnot(failure_detected)

if (requireNamespace("terra", quietly = TRUE)) {
  site_df <- read.csv(
    "/g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv",
    stringsAsFactors = FALSE
  )
  extracted <- env$extract_site_year(site_df[12, ], 2023)
  pilot_dates <- as.Date(c(
    "2023-01-01",
    "2023-01-02",
    "2023-01-03"
  ))
  pilot_rows <- extracted[extracted$date %in% pilot_dates, ]
  stopifnot(nrow(pilot_rows) == 3L)
  stopifnot(all(is.finite(pilot_rows$modis_ndvi)))
  stopifnot(all(is.finite(pilot_rows$viirs_ndvi)))
  stopifnot(
    isTRUE(
      all.equal(
        pilot_rows$delta_ndvi,
        pilot_rows$modis_ndvi - pilot_rows$viirs_ndvi
      )
    )
  )
}

temporary_figure_dir <- tempfile("modis_viirs_figures_")
dir.create(temporary_figure_dir)
env$FIGURE_DIR <- temporary_figure_dir
site_ids <- c(
  "ALP", "CPR", "CUM", "GAP", "GIN", "RIG",
  "SAM", "TUM", "WAR", "WHR", "WOM", "YNC"
)
synthetic_daily <- do.call(
  rbind,
  lapply(site_ids, function(site_id) {
    data.frame(
      date       = as.Date("2020-01-01") + seq_len(3),
      year       = 2020,
      sitename   = site_id,
      siteid     = site_id,
      modis_ndvi = c(0.2, 0.4, 0.6),
      viirs_ndvi = c(0.21, 0.39, 0.61),
      delta_ndvi = c(-0.01, 0.01, -0.01)
    )
  })
)
synthetic_site_metrics <- env$summarise_groups(
  synthetic_daily,
  c("sitename", "siteid")
)
synthetic_year_metrics <- do.call(
  rbind,
  lapply(site_ids, function(site_id) {
    data.frame(
      sitename = site_id,
      siteid   = site_id,
      year     = 2016:2023,
      bias     = seq(-0.01, 0.01, length.out = 8)
    )
  })
)
env$plot_modis_viirs_tower_scatterplot(
  synthetic_daily,
  synthetic_site_metrics
)
env$plot_modis_viirs_annual_difference(synthetic_daily)
stopifnot(
  file.exists(
    file.path(
      temporary_figure_dir,
      "modis_viirs_tower_scatterplot.png"
    )
  )
)
stopifnot(
  file.exists(
    file.path(
      temporary_figure_dir,
      "modis_viirs_annual_difference.png"
    )
  )
)

message("comparison metric tests passed")
