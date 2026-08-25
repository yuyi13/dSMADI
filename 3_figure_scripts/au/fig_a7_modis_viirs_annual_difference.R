#!/usr/bin/env Rscript
# Script: fig_a7_modis_viirs_annual_difference.R
# Objective: Plot daily MODIS-minus-VIIRS NDVI differences for four agricultural sites as annual violins with jittered samples.
# Author: Yi Yu
# Created: 2026-07-06
# Last updated: 2026-08-25
# Inputs: /scratch/os22/yy4778/agri_drought/2_viirs_ndvi_nbar/comparison/tower_daily_modis_viirs.csv
# Outputs: /g/data/ym05/agri_drought/figures/modis_viirs_annual_difference.png
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au/fig_a7_modis_viirs_annual_difference.R
# Dependencies: Base R and R packages ggsci and vioplot

VIIRS_ROOT <- file.path(
  "/scratch/os22/yy4778",
  "agri_drought",
  "2_viirs_ndvi_nbar"
)
COMPARISON_DIR <- file.path(VIIRS_ROOT, "comparison")
FIGURE_DIR <- "/g/data/ym05/agri_drought/figures"
FOCAL_SITE_IDS <- c("CPR", "RIG", "WHR", "YNC")
OUTLIER_IQR_MULTIPLIER <- 1.5
JITTER_HALF_WIDTH <- 0.055


annual_difference_plot_settings <- function() {
  list(
    axis_cex          = 4.0,
    label_cex         = 4.0,
    panel_label_cex   = 4.0,
    metric_cex        = 4.0,
    legend_cex        = 4.5,
    jitter_cex        = 2.8,
    violin_wex        = 0.60,
    violin_lwd        = 2.2,
    trend_lwd         = 4.0,
    zero_lwd          = 2.0,
    mgp               = c(2, 3, 0)
  )
}


annual_difference_axis_labels <- function() {
  list(
    x = NA_character_,
    y = NA_character_
  )
}


annual_difference_colours <- function() {
  if (!requireNamespace("ggsci", quietly = TRUE)) {
    stop("The R package 'ggsci' is required for comparison plot colours.")
  }

  scicol <- ggsci::pal_nejm("default", alpha = 1)(4)
  list(
    scicol        = scicol,
    violin_fill   = grDevices::adjustcolor(
      scicol,
      alpha.f = 0.4
    ),
    jitter_fill   = grDevices::adjustcolor(
      scicol,
      alpha.f = 0.6
    ),
    jitter_border = grDevices::adjustcolor(
      "grey80",
      alpha.f = 1
    )
  )
}


highlight_site_colours <- function() {
  scicol <- annual_difference_colours()$scicol
  c(
    CPR = scicol[1],
    RIG = scicol[2],
    WHR = scicol[3],
    YNC = scicol[4]
  )
}


validate_annual_violin_columns <- function(daily_df) {
  required_columns <- c(
    "siteid",
    "delta_ndvi"
  )
  missing_columns <- setdiff(
    required_columns,
    names(daily_df)
  )
  if (length(missing_columns) > 0L) {
    stop(
      sprintf(
        "Daily comparison data are missing columns: %s",
        paste(missing_columns, collapse = ", ")
      )
    )
  }
  if (!("year" %in% names(daily_df)) && !("date" %in% names(daily_df))) {
    stop("Daily comparison data must include either 'year' or 'date'.")
  }

  TRUE
}


tukey_outlier_bounds <- function(
  values,
  multiplier = OUTLIER_IQR_MULTIPLIER
) {
  finite_values <- values[is.finite(values)]
  if (length(finite_values) < 4L) {
    return(
      c(
        lower = -Inf,
        upper = Inf
      )
    )
  }

  quartiles <- stats::quantile(
    finite_values,
    probs = c(0.25, 0.75),
    na.rm = TRUE,
    names = FALSE,
    type = 7
  )
  iqr_value <- diff(quartiles)
  if (!is.finite(iqr_value) || iqr_value <= 0) {
    return(
      c(
        lower = -Inf,
        upper = Inf
      )
    )
  }

  c(
    lower = quartiles[1] - multiplier * iqr_value,
    upper = quartiles[2] + multiplier * iqr_value
  )
}


flag_annual_violin_outliers <- function(
  data_df,
  multiplier = OUTLIER_IQR_MULTIPLIER
) {
  output <- data_df
  output$annual_violin_outlier <- FALSE
  output$annual_violin_lower <- NA_real_
  output$annual_violin_upper <- NA_real_
  if (nrow(output) == 0L) {
    return(output)
  }

  group_id <- interaction(
    output$year,
    output$siteid,
    drop = TRUE,
    lex.order = TRUE
  )
  group_rows <- split(
    seq_len(nrow(output)),
    group_id
  )
  for (rows in group_rows) {
    bounds <- tukey_outlier_bounds(
      output$delta_ndvi[rows],
      multiplier = multiplier
    )
    output$annual_violin_lower[rows] <- bounds[["lower"]]
    output$annual_violin_upper[rows] <- bounds[["upper"]]
    output$annual_violin_outlier[rows] <-
      output$delta_ndvi[rows] < bounds[["lower"]] |
      output$delta_ndvi[rows] > bounds[["upper"]]
  }

  output
}


prepare_modis_viirs_annual_violin_data <- function(
  daily_df,
  filter_outliers = TRUE,
  outlier_multiplier = OUTLIER_IQR_MULTIPLIER
) {
  validate_annual_violin_columns(daily_df)
  output <- daily_df
  if (!("year" %in% names(output))) {
    output$date <- as.Date(output$date)
    output$year <- as.integer(format(output$date, "%Y"))
  }
  if (!("date" %in% names(output))) {
    output$date <- as.Date(NA)
  }

  output$delta_ndvi <- as.numeric(output$delta_ndvi)
  output$year <- as.integer(output$year)
  output <- output[
    output$siteid %in% FOCAL_SITE_IDS &
      is.finite(output$delta_ndvi) &
      is.finite(output$year),
    ,
    drop = FALSE
  ]
  output$siteid <- factor(
    output$siteid,
    levels = FOCAL_SITE_IDS
  )
  output <- flag_annual_violin_outliers(
    output,
    multiplier = outlier_multiplier
  )
  if (filter_outliers) {
    output <- output[
      !output$annual_violin_outlier,
      ,
      drop = FALSE
    ]
  }
  output <- output[
    order(
      output$year,
      output$siteid,
      output$date
    ),
    ,
    drop = FALSE
  ]
  row.names(output) <- NULL

  output
}


annual_violin_positions <- function(years) {
  data.frame(
    year = years,
    x    = years
  )
}


annual_panel_layout <- function() {
  matrix(
    seq_along(FOCAL_SITE_IDS),
    nrow = 2,
    byrow = TRUE
  )
}


annual_trend_significance <- function(p_value) {
  if (!is.finite(p_value)) {
    return("n.s.")
  }
  if (p_value < 0.001) {
    return("***")
  }
  if (p_value < 0.01) {
    return("**")
  }
  if (p_value < 0.05) {
    return("*")
  }
  "n.s."
}


format_p_expression <- function(p_value) {
  if (!is.finite(p_value)) {
    return(bquote(italic(p) == "NA"))
  }
  if (p_value < 0.001) {
    return(bquote(italic(p) < 0.001))
  }
  formatted_p_value <- sprintf("%.3f", p_value)
  bquote(italic(p) == .(formatted_p_value))
}


annual_site_trend_metrics <- function(site_df) {
  matched <- site_df[
    is.finite(site_df$year) &
      is.finite(site_df$delta_ndvi),
    ,
    drop = FALSE
  ]
  matched_n <- nrow(matched)
  if (matched_n < 3L || length(unique(matched$year)) < 2L) {
    return(
      data.frame(
        n         = matched_n,
        slope     = NA_real_,
        p_value   = NA_real_,
        r_squared = NA_real_
      )
    )
  }

  fit <- stats::lm(
    delta_ndvi ~ year,
    data = matched
  )
  fit_summary <- summary(fit)
  coefficient_table <- coef(fit_summary)
  data.frame(
    n         = matched_n,
    slope     = coefficient_table["year", "Estimate"],
    p_value   = coefficient_table["year", "Pr(>|t|)"],
    r_squared = fit_summary$r.squared
  )
}


annual_metric_label <- function(trend_metrics) {
  slope_label <- sprintf("%.4f", trend_metrics$slope)
  significance_label <- annual_trend_significance(
    trend_metrics$p_value
  )
  p_expression <- format_p_expression(trend_metrics$p_value)
  r_squared_label <- sprintf("%.2f", trend_metrics$r_squared)
  n_label <- sprintf("%d", trend_metrics$n)

  # Plotmath renders the unit exponent and R-squared as true superscripts.
  as.expression(
    bquote(
      slope == .(slope_label) ~ yr^{-1} ~ .(significance_label) ~
        "|" ~ .(p_expression) ~ "|" ~ R^2 == .(r_squared_label) ~
        "|" ~ N == .(n_label)
    )
  )
}


annual_trend_prediction <- function(site_df, plot_years) {
  matched <- site_df[
    is.finite(site_df$year) &
      is.finite(site_df$delta_ndvi),
    ,
    drop = FALSE
  ]
  if (nrow(matched) < 3L || length(unique(matched$year)) < 2L) {
    return(NULL)
  }

  fit <- stats::lm(
    delta_ndvi ~ year,
    data = matched
  )
  prediction_years <- seq(
    min(plot_years),
    max(plot_years),
    length.out = 100
  )
  prediction_df <- data.frame(
    year = prediction_years
  )
  predictions <- stats::predict(
    fit,
    newdata = prediction_df,
    interval = "confidence"
  )
  data.frame(
    year = prediction_years,
    fit  = predictions[, "fit"],
    lwr  = predictions[, "lwr"],
    upr  = predictions[, "upr"]
  )
}


draw_annual_trend_band <- function(
  trend_prediction,
  site_colour
) {
  if (is.null(trend_prediction)) {
    return(invisible(FALSE))
  }
  polygon(
    x = c(
      trend_prediction$year,
      rev(trend_prediction$year)
    ),
    y = c(
      trend_prediction$lwr,
      rev(trend_prediction$upr)
    ),
    col = grDevices::adjustcolor(
      site_colour,
      alpha.f = 0.18
    ),
    border = NA
  )
  invisible(TRUE)
}


draw_annual_trend_line <- function(
  trend_prediction,
  site_colour,
  settings
) {
  if (is.null(trend_prediction)) {
    return(invisible(FALSE))
  }
  lines(
    trend_prediction$year,
    trend_prediction$fit,
    col = site_colour,
    lwd = settings$trend_lwd,
    lty = 2
  )
  invisible(TRUE)
}


draw_annual_vioplot <- function(
  values,
  x_position,
  fill_colour,
  border_colour,
  settings,
  outlier_multiplier = OUTLIER_IQR_MULTIPLIER
) {
  finite_values <- values[is.finite(values)]
  if (length(finite_values) == 0L) {
    return(invisible(FALSE))
  }
  if (length(unique(finite_values)) < 2L) {
    segments(
      x0 = x_position - JITTER_HALF_WIDTH,
      y0 = finite_values[1],
      x1 = x_position + JITTER_HALF_WIDTH,
      y1 = finite_values[1],
      col = border_colour,
      lwd = settings$violin_lwd
    )
    return(invisible(TRUE))
  }

  vioplot::vioplot(
    finite_values,
    at = x_position,
    add = TRUE,
    col = fill_colour,
    border = border_colour,
    lwd = settings$violin_lwd,
    wex = settings$violin_wex,
    drawRect = FALSE,
    axes = FALSE,
    names = NA,
    range = outlier_multiplier
  )

  invisible(TRUE)
}


deterministic_jitter_offsets <- function(
  n_values,
  half_width = JITTER_HALF_WIDTH
) {
  if (n_values <= 1L) {
    return(rep(0, n_values))
  }
  scaled <- ((seq_len(n_values) * 37L) %% 101L) / 100 - 0.5
  scaled * 2 * half_width
}


plot_modis_viirs_annual_difference <- function(
  daily_df,
  output_file = file.path(
    FIGURE_DIR,
    "modis_viirs_annual_difference.png"
  ),
  filter_outliers = TRUE,
  outlier_multiplier = OUTLIER_IQR_MULTIPLIER
) {
  axis_labels <- annual_difference_axis_labels()
  plot_colours <- annual_difference_colours()
  site_colours <- highlight_site_colours()
  settings <- annual_difference_plot_settings()
  if (!requireNamespace("vioplot", quietly = TRUE)) {
    stop("The R package 'vioplot' is required.")
  }

  plot_df <- prepare_modis_viirs_annual_violin_data(
    daily_df,
    filter_outliers = filter_outliers,
    outlier_multiplier = outlier_multiplier
  )
  if (nrow(plot_df) == 0L) {
    stop("No finite daily MODIS-VIIRS differences are available for CPR, RIG, WHR, or YNC.")
  }

  plot_years <- sort(unique(plot_df$year))
  y_range <- range(plot_df$delta_ndvi)
  if (diff(y_range) == 0) {
    y_range <- y_range + c(-0.01, 0.01)
  } else {
    y_range <- y_range + c(-1, 1) * diff(y_range) * 0.08
  }
  positions <- annual_violin_positions(plot_years)

  png(
    output_file,
    width = 3000,
    height = 1800
  )
  on.exit(dev.off(), add = TRUE)
  layout(annual_panel_layout())
  par(
    family = "Arial",
    mar = c(7.0, 7.6, 2.6, 1.8),
    oma = c(6.2, 1, 0.5, 0.5),
    mgp = settings$mgp,
    cex.axis = settings$axis_cex,
    cex.lab = settings$label_cex
  )

  for (site_index in seq_along(FOCAL_SITE_IDS)) {
    site_id <- FOCAL_SITE_IDS[site_index]
    site_colour <- site_colours[[site_id]]
    site_df <- plot_df[
      plot_df$siteid == site_id,
      ,
      drop = FALSE
    ]
    trend_metrics <- annual_site_trend_metrics(site_df)
    trend_prediction <- annual_trend_prediction(site_df, plot_years)
    plot(
      NA,
      xlim = range(plot_years) + c(-0.55, 0.55),
      ylim = y_range,
      xlab = NA,
      ylab = axis_labels$y,
      xaxt = "n",
      cex.lab = settings$label_cex,
      cex.axis = settings$axis_cex
    )
    axis(
      1,
      at = plot_years,
      labels = plot_years,
      cex.axis = settings$axis_cex
    )
    abline(
      h = 0,
      lty = 2,
      lwd = settings$zero_lwd
    )
    draw_annual_trend_band(
      trend_prediction,
      site_colour
    )

    for (row_index in seq_len(nrow(positions))) {
      position_row <- positions[row_index, ]
      values <- site_df$delta_ndvi[
        site_df$year == position_row$year
      ]
      draw_annual_vioplot(
        values = values,
        x_position = position_row$x,
        fill_colour = plot_colours$violin_fill[site_index],
        border_colour = site_colour,
        settings = settings,
        outlier_multiplier = outlier_multiplier
      )
      points(
        position_row$x + deterministic_jitter_offsets(length(values)),
        values,
        pch = 21,
        bg = plot_colours$jitter_fill[site_index],
        col = plot_colours$jitter_border,
        cex = settings$jitter_cex,
        lwd = 1.3
      )
    }
    draw_annual_trend_line(
      trend_prediction,
      site_colour,
      settings = settings
    )
    legend(
      "topleft",
      legend = sprintf(
        "(%s) %s",
        letters[site_index],
        site_id
      ),
      text.col = "black",
      bty = "n",
      cex = settings$panel_label_cex
    )
    legend(
      "bottom",
      legend = annual_metric_label(trend_metrics),
      bty = "n",
      cex = settings$metric_cex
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
  if ("date" %in% names(daily_df)) {
    daily_df$date <- as.Date(daily_df$date)
  }
  plot_modis_viirs_annual_difference(daily_df)
}


if (sys.nframe() == 0L) {
  main()
}
