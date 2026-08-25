#!/usr/bin/env Rscript
# Script: fig_a6_modis_viirs_scatterplot.R
# Objective: Plot the 12-site MODIS-VIIRS tower NDVI scatterplot.
# Author: Yi Yu
# Created: 2026-07-06
# Last updated: 2026-08-25
# Inputs: /scratch/os22/yy4778/agri_drought/2_viirs_ndvi_nbar/comparison/tower_daily_modis_viirs.csv
# Outputs: /g/data/ym05/agri_drought/figures/modis_viirs_tower_scatterplot.png
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au/fig_a6_modis_viirs_scatterplot.R
# Dependencies: Base R and R package ggsci

VIIRS_ROOT <- file.path(
  "/scratch/os22/yy4778",
  "agri_drought",
  "2_viirs_ndvi_nbar"
)
COMPARISON_DIR <- file.path(VIIRS_ROOT, "comparison")
FIGURE_DIR <- "/g/data/ym05/agri_drought/figures"
OUTLIER_MAD_MULTIPLIER <- 3
OUTLIER_MIN_SITE_N <- 8L


scatter_axis_labels <- function() {
  list(
    x = NA_character_,
    y = NA_character_,
    difference = "MODIS NDVI - VIIRS NDVI"
  )
}


scatter_colours <- function() {
  if (!requireNamespace("ggsci", quietly = TRUE)) {
    stop("The R package 'ggsci' is required for comparison plot colours.")
  }

  scicol <- ggsci::pal_nejm("default", alpha = 1)(4)
  list(
    scicol                  = scicol,
    point_border            = "grey80",
    scatter_fill            = scicol[2],
    scatter_fill_alpha      = grDevices::adjustcolor(
      scicol[2],
      alpha.f = 1
    )
  )
}


comparison_axis_labels <- scatter_axis_labels
comparison_colours <- scatter_colours


matched_pair_rows <- function(data_df) {
  is.finite(data_df$modis_ndvi) &
    is.finite(data_df$viirs_ndvi) &
    is.finite(data_df$delta_ndvi)
}


calculate_scatter_metrics <- function(data_df) {
  matched <- data_df[
    matched_pair_rows(data_df),
    ,
    drop = FALSE
  ]
  matched_n <- nrow(matched)

  correlation <- if (matched_n > 1L) {
    suppressWarnings(
      cor(matched$modis_ndvi, matched$viirs_ndvi)
    )
  } else {
    NA_real_
  }

  data.frame(
    n           = matched_n,
    modis_mean  = if (matched_n > 0L) {
      mean(matched$modis_ndvi)
    } else {
      NA_real_
    },
    viirs_mean  = if (matched_n > 0L) {
      mean(matched$viirs_ndvi)
    } else {
      NA_real_
    },
    bias        = if (matched_n > 0L) {
      mean(matched$delta_ndvi)
    } else {
      NA_real_
    },
    median_bias = if (matched_n > 0L) {
      median(matched$delta_ndvi)
    } else {
      NA_real_
    },
    ubrmse      = if (matched_n > 1L) {
      sd(matched$delta_ndvi)
    } else {
      NA_real_
    },
    rmse        = if (matched_n > 0L) {
      sqrt(mean(matched$delta_ndvi^2))
    } else {
      NA_real_
    },
    correlation = correlation
  )
}


robust_delta_parameters <- function(
  delta_values,
  mad_multiplier = OUTLIER_MAD_MULTIPLIER
) {
  finite_delta <- delta_values[is.finite(delta_values)]
  if (length(finite_delta) < 3L) {
    return(
      list(
        center    = NA_real_,
        scale     = NA_real_,
        threshold = NA_real_
      )
    )
  }

  center <- median(finite_delta)
  scale <- stats::mad(
    finite_delta,
    center = center,
    constant = 1.4826,
    na.rm = TRUE
  )
  if (!is.finite(scale) || scale <= 0) {
    scale <- stats::IQR(
      finite_delta,
      na.rm = TRUE
    ) / 1.349
  }
  if (!is.finite(scale) || scale <= 0) {
    return(
      list(
        center    = center,
        scale     = NA_real_,
        threshold = NA_real_
      )
    )
  }

  list(
    center    = center,
    scale     = scale,
    threshold = mad_multiplier * scale
  )
}


flag_scatter_outliers <- function(
  data_df,
  group_column = "siteid",
  min_group_n = OUTLIER_MIN_SITE_N,
  mad_multiplier = OUTLIER_MAD_MULTIPLIER
) {
  required_columns <- c(
    group_column,
    "modis_ndvi",
    "viirs_ndvi",
    "delta_ndvi"
  )
  missing_columns <- setdiff(
    required_columns,
    names(data_df)
  )
  if (length(missing_columns) > 0L) {
    stop(
      sprintf(
        "Cannot flag scatter outliers; missing columns: %s",
        paste(missing_columns, collapse = ", ")
      )
    )
  }

  output <- data_df
  output$scatter_outlier <- FALSE
  output$outlier_delta_center <- NA_real_
  output$outlier_delta_scale <- NA_real_
  output$outlier_delta_threshold <- NA_real_
  if (nrow(output) == 0L) {
    return(output)
  }

  matched_rows <- matched_pair_rows(output)
  global_parameters <- robust_delta_parameters(
    output$delta_ndvi[matched_rows],
    mad_multiplier = mad_multiplier
  )
  group_values <- unique(output[[group_column]])

  for (group_value in group_values) {
    group_match <- output[[group_column]] == group_value
    group_rows <- group_match & matched_rows
    if (!any(group_rows)) {
      next
    }

    group_delta <- output$delta_ndvi[group_rows]
    group_parameters <- if (
      sum(is.finite(group_delta)) >= min_group_n
    ) {
      robust_delta_parameters(
        group_delta,
        mad_multiplier = mad_multiplier
      )
    } else {
      global_parameters
    }
    if (
      !is.finite(group_parameters$threshold) ||
        group_parameters$threshold <= 0
    ) {
      next
    }

    output$outlier_delta_center[group_rows] <-
      group_parameters$center
    output$outlier_delta_scale[group_rows] <-
      group_parameters$scale
    output$outlier_delta_threshold[group_rows] <-
      group_parameters$threshold
    output$scatter_outlier[group_rows] <-
      abs(output$delta_ndvi[group_rows] - group_parameters$center) >
      group_parameters$threshold
  }

  output
}


prepare_scatter_plot_inputs <- function(daily_df) {
  flagged_df <- flag_scatter_outliers(daily_df)
  matched_rows <- matched_pair_rows(flagged_df)
  keep_rows <- matched_rows & !flagged_df$scatter_outlier
  filtered_df <- flagged_df[
    keep_rows,
    ,
    drop = FALSE
  ]

  site_ids <- unique(flagged_df$siteid)
  if (length(site_ids) == 0L) {
    return(
      list(
        daily_df   = filtered_df,
        flagged_df = flagged_df,
        metrics    = data.frame()
      )
    )
  }

  metric_rows <- lapply(site_ids, function(site_id) {
    site_rows <- flagged_df$siteid == site_id
    matched_site_rows <- site_rows & matched_rows
    kept_site_rows <- site_rows & keep_rows
    site_data <- flagged_df[
      kept_site_rows,
      ,
      drop = FALSE
    ]
    site_name <- unique(flagged_df$sitename[site_rows])[1]
    cbind(
      data.frame(
        sitename = site_name,
        siteid   = site_id
      ),
      calculate_scatter_metrics(site_data),
      data.frame(
        total_n   = sum(matched_site_rows),
        outlier_n = sum(
          flagged_df$scatter_outlier[matched_site_rows]
        ),
        kept_n    = sum(kept_site_rows)
      )
    )
  })
  metrics <- do.call(
    rbind,
    metric_rows
  )
  row.names(metrics) <- NULL

  list(
    daily_df   = filtered_df,
    flagged_df = flagged_df,
    metrics    = metrics
  )
}


scatter_legend_n_label <- function(site_metrics) {
  sprintf(
    "%d",
    site_metrics$n
  )
}


plot_modis_viirs_tower_scatterplot <- function(
  daily_df,
  metrics_by_site = NULL,
  output_file = file.path(
    FIGURE_DIR,
    "modis_viirs_tower_scatterplot.png"
  )
) {
  axis_labels <- scatter_axis_labels()
  plot_colours <- scatter_colours()
  scatter_inputs <- prepare_scatter_plot_inputs(daily_df)
  scatter_df <- scatter_inputs$daily_df
  scatter_metrics <- scatter_inputs$metrics

  png(
    output_file,
    width = 1500,
    height = 1000
  )
  on.exit(dev.off(), add = TRUE)

  site_ids <- scatter_metrics$siteid
  layout(
    matrix(
      seq_len(length(site_ids)),
      nrow = 3,
      byrow = TRUE
    )
  )
  par(
    family = "Arial",
    mar = c(2.5, 3.5, 1.5, 0.5),
    mgp = c(3, 1.6, 0)
  )

  for (site_index in seq_along(site_ids)) {
    site_id <- site_ids[site_index]
    site_data <- scatter_df[
      scatter_df$siteid == site_id,
      ,
      drop = FALSE
    ]
    site_metrics <- scatter_metrics[
      scatter_metrics$siteid == site_id,
      ,
      drop = FALSE
    ]
    n_label <- scatter_legend_n_label(site_metrics)

    plot(
      site_data$viirs_ndvi,
      site_data$modis_ndvi,
      xlim = c(0, 1),
      ylim = c(0, 1),
      xlab = axis_labels$x,
      ylab = axis_labels$y,
      pch = 21,
      bg = plot_colours$scatter_fill_alpha,
      col = plot_colours$point_border,
      cex = 2,
      cex.lab = 1.5,
      cex.axis = 2
    )
    abline(
      a = 0,
      b = 1
    )
    legend(
      x = -0.08,
      y = 1.05,
      legend = sprintf(
        "(%s) %s (N = %s)",
        letters[site_index],
        site_id,
        n_label
      ),
      bty = "n",
      cex = 2
    )
    legend(
      "bottomright",
      legend = c(
        sprintf(
          "Bias = %.2f",
          site_metrics$bias
        ),
        sprintf(
          "ubRMSE = %.2f",
          site_metrics$ubrmse
        ),
        sprintf(
          "R = %.2f",
          site_metrics$correlation
        )
      ),
      text.col = "black",
      bty = "n",
      cex = 2
    )
  }

  invisible(output_file)
}


main <- function() {
  input_file <- file.path(
    COMPARISON_DIR,
    "tower_daily_modis_viirs.csv"
  )
  if (!file.exists(input_file)) {
    stop(
      sprintf(
        "Daily comparison CSV was not found: %s",
        input_file
      )
    )
  }
  dir.create(
    FIGURE_DIR,
    recursive = TRUE,
    showWarnings = FALSE
  )
  daily_df <- read.csv(
    input_file,
    stringsAsFactors = FALSE
  )
  daily_df$date <- as.Date(daily_df$date)
  plot_modis_viirs_tower_scatterplot(daily_df)
}


if (sys.nframe() == 0L) {
  main()
}
