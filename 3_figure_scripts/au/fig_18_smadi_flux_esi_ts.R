#!/usr/bin/env Rscript
# Script: fig_18_smadi_flux_esi_ts.R
# Objective: Plot SMADI, dSMADI, OzFlux ESI, AET, and PET time series for selected OzFlux sites.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-07-05
# Last updated: 2026-08-25
# Inputs: /scratch/os22/yy4778/agri_drought/flux_esi_pipeline/outputs/tower_window_flux_esi.csv; /g/data/ym05/agri_drought/4_smadi_extracted/in_situ/extracted/*_extracted_data.csv; /g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv
# Outputs: /g/data/ym05/agri_drought/figures/smadi_flux_esi_ts.png; /g/data/ym05/agri_drought/figures/smadi_flux_esi_aet_pet_legend.png
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au/fig_18_smadi_flux_esi_ts.R
# Dependencies: R packages ggsci; R base packages graphics, grDevices, stats

options(stringsAsFactors = FALSE)
library(ggsci)

TARGET_SITES <- c("CPR", "RIG", "WHR", "YNC")
PLOT_START   <- as.Date("2016-01-01")
PLOT_END     <- as.Date("2022-03-31")
WINDOW_DAYS  <- 1
RIGHT_MAX    <- 10
plot_tz      <- "UTC"

window_path  <- "/scratch/os22/yy4778/agri_drought/flux_esi_pipeline/outputs/tower_window_flux_esi.csv"
smadi_dir    <- "/g/data/ym05/agri_drought/4_smadi_extracted/in_situ/extracted"
site_path    <- "/g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv"
out_png      <- "/g/data/ym05/agri_drought/figures/smadi_flux_esi_ts.png"
out_legend   <- "/g/data/ym05/agri_drought/figures/smadi_flux_esi_aet_pet_legend.png"

if (!file.exists(window_path)) {
  stop("Missing tower-window ESI table: ", window_path)
}
if (!file.exists(site_path)) {
  stop("Missing OzFlux site table: ", site_path)
}

read_flux_tables <- function() {
  window_df <- read.csv(window_path)
  site_df   <- read.csv(site_path)

  window_df$date <- as.Date(window_df$date)

  list(
    windows = window_df,
    sites   = site_df
  )
}

week_floor <- function(date_vec) {
  date_vec - as.integer(format(date_vec, "%w"))
}

median_na <- function(x) {
  if (all(is.na(x))) {
    return(NA_real_)
  }
  median(x, na.rm = TRUE)
}

scale_rate_to_left_axis <- function(rate_mm_day) {
  rate_mm_day / RIGHT_MAX
}

draw_flux_bars <- function(date_vec, aet_rate, pet_rate) {
  valid_idx <- which(!is.na(aet_rate) & !is.na(pet_rate))
  if (length(valid_idx) == 0) {
    return(invisible(NULL))
  }

  pet_display <- pmin(pet_rate[valid_idx], RIGHT_MAX)
  aet_display <- pmin(aet_rate[valid_idx], pet_rate[valid_idx], RIGHT_MAX)
  aet_top     <- scale_rate_to_left_axis(aet_display)
  pet_top     <- scale_rate_to_left_axis(pet_display)
  bar_half_width <- 2.7

  rect(
    xleft   = date_vec[valid_idx] - bar_half_width,
    xright  = date_vec[valid_idx] + bar_half_width,
    ybottom = 0,
    ytop    = aet_top,
    col     = COL_AET,
    border  = NA
  )
  rect(
    xleft   = date_vec[valid_idx] - bar_half_width,
    xright  = date_vec[valid_idx] + bar_half_width,
    ybottom = aet_top,
    ytop    = pet_top,
    col     = COL_PET,
    border  = NA
  )

  invisible(NULL)
}

same_sample_spearman <- function(plot_data) {
  correlation_idx <- complete.cases(
    plot_data$smadi_5km,
    plot_data$smadi_100m,
    plot_data$esi_index
  )
  correlation_n <- sum(correlation_idx)
  if (correlation_n <= 1) {
    return(list(smadi = NA_real_, dsmadi = NA_real_, n = correlation_n))
  }

  list(
    smadi  = cor(
      plot_data$smadi_5km[correlation_idx],
      plot_data$esi_index[correlation_idx],
      method = "spearman"
    ),
    dsmadi = cor(
      plot_data$smadi_100m[correlation_idx],
      plot_data$esi_index[correlation_idx],
      method = "spearman"
    ),
    n = correlation_n
  )
}

weekly_smadi <- function(sitename) {
  smadi_path <- file.path(smadi_dir, paste0(sitename, "_extracted_data.csv"))
  if (!file.exists(smadi_path)) {
    stop("Missing extracted SMADI table: ", smadi_path)
  }

  smadi_df <- read.csv(smadi_path)
  smadi_df$time_utc <- as.POSIXct(smadi_df$time_utc, format = "%Y-%m-%d %H:%M", tz = plot_tz)
  smadi_df$week     <- week_floor(as.Date(smadi_df$time_utc))
  smadi_df[smadi_df == Inf]  <- NA
  smadi_df[smadi_df == -Inf] <- NA

  aggregate(
    cbind(smadi_5km, smadi_100m) ~ week,
    data      = smadi_df,
    FUN       = median_na,
    na.action = na.pass
  )
}

weekly_flux <- function(window_df, site_id, window_days) {
  flux_df <- window_df[
    window_df$source == "ozflux_l3" &
      window_df$site_id == site_id &
      window_df$window_days == window_days,
  ]
  flux_df$week     <- week_floor(flux_df$date)
  flux_df$aet_rate <- flux_df$aet_mm / window_days
  flux_df$pet_rate <- flux_df$pet_mm / window_days
  flux_df$esi_index <- pmin(flux_df$esi_raw, 1)

  aggregate(
    cbind(esi_index, aet_rate, pet_rate) ~ week,
    data      = flux_df,
    FUN       = median_na,
    na.action = na.pass
  )
}

plot_one_site <- function(window_df, site_row, panel_id, window_days) {
  site_id   <- site_row$siteid
  sitename  <- site_row$sitename
  smadi_ts  <- weekly_smadi(sitename)
  flux_ts   <- weekly_flux(window_df, site_id, window_days)
  plot_data <- merge(smadi_ts, flux_ts, by = "week", all = TRUE)
  plot_data <- plot_data[
    plot_data$week >= PLOT_START &
      plot_data$week <= PLOT_END,
  ]

  par(mgp = c(0, 2, 0))
  plot(
    plot_data$week,
    plot_data$esi_index,
    type = "n",
    xlim = c(PLOT_START, PLOT_END),
    ylim = c(0, 1),
    xlab = "",
    ylab = "",
    axes = FALSE
  )

  black_summer_start <- as.Date("2019-11-01")
  black_summer_end   <- as.Date("2020-01-31")
  rect(
    xleft   = black_summer_start,
    xright  = black_summer_end,
    ybottom = 0,
    ytop    = 5,
    col     = rgb(1, 0.8, 0.8, 0.6),
    border  = NA
  )

  draw_flux_bars(plot_data$week, plot_data$aet_rate, plot_data$pet_rate)

  lines(plot_data$week, plot_data$esi_index, col = COL_ESI, lwd = 2.3)
  points(plot_data$week, plot_data$esi_index, col = COL_ESI, pch = 19)

  lines(plot_data$week, plot_data$smadi_5km, col = COL_SMADI, lwd = 2)
  points(plot_data$week, plot_data$smadi_5km, col = COL_SMADI, pch = 19)

  lines(plot_data$week, plot_data$smadi_100m, col = COL_DSMADI, lwd = 2)
  points(plot_data$week, plot_data$smadi_100m, col = COL_DSMADI, pch = 19)

  axis.Date(1, at = seq(PLOT_START, PLOT_END, by = "1 year"), format = "%Y", cex.axis = 2.5)
  axis(2, at = seq(0, 1, by = 0.25), las = 1, cex.axis = 2.5)
  axis(
    4,
    at     = seq(0, 1, by = 0.25),
    labels = seq(0, RIGHT_MAX, length.out = 5),
    las    = 1,
    cex.axis = 2.5
  )
  box()

  legend(
    "topleft",
    legend = sprintf("(%s) %s", letters[panel_id], site_id),
    bty    = "n",
    cex    = 2.5
  )

  correlations <- same_sample_spearman(plot_data)
  main_legend <- as.expression(list(
    bquote("SMADI (5 km): " * R[abs] == .(sprintf("%.2f", abs(correlations$smadi))) * " (N = " * .(correlations$n) * ")"),
    bquote("dSMADI (100 m): " * R[abs] == .(sprintf("%.2f", abs(correlations$dsmadi))) * " (N = " * .(correlations$n) * ")"),
    "OzFlux ESI"
  ))

  legend_x <- if (site_id %in% c("CPR", "RIG")) {
    as.Date("2016-06-01")
  } else {
    "topright"
  }
  legend(
    legend_x,
    y = if (is.character(legend_x)) NULL else 1.05,
    legend = main_legend,
    col = c(COL_SMADI, COL_DSMADI, COL_ESI),
    lty = c(1, 1, 1),
    pch = c(19, 19, 19),
    lwd = c(2, 2, 2.3),
    bty = "n",
    cex = 2.5
  )

}

tables      <- read_flux_tables()
window_days <- WINDOW_DAYS

cat(sprintf("Using %d-day OzFlux ESI_raw before weekly plotting composite.\n", window_days))

tables$windows[tables$windows == Inf]  <- NA
tables$windows[tables$windows == -Inf] <- NA

site_df <- tables$sites[tables$sites$siteid %in% TARGET_SITES, ]
site_df$siteid <- factor(site_df$siteid, levels = TARGET_SITES)
site_df <- site_df[order(site_df$siteid), ]

SCICOL <- pal_nejm("default", alpha = 0.6)(6)
COL_SMADI  <- SCICOL[1]
COL_DSMADI <- SCICOL[2]
COL_ESI    <- SCICOL[3]
COL_AET    <- SCICOL[4]
COL_PET    <- SCICOL[5]

png(out_png, width = 1600, height = 900)
on.exit(dev.off(), add = TRUE)

layout(rbind(1, 2, 3, 4))
par(family = "Arial", mar = c(3, 6.6, 0.5, 5.6))

for (i in seq_along(TARGET_SITES)) {
  plot_one_site(tables$windows, site_df[i, ], i, window_days)
}

dev.off()
on.exit(NULL, add = FALSE)

png(out_legend, width = 560, height = 140)
par(family = "Arial", mar = c(0, 0, 0, 0))
plot.new()
legend(
  "center",
  legend = c("AET", "PET"),
  col    = c(COL_AET, COL_PET),
  pch    = c(15, 15),
  horiz  = TRUE,
  bty    = "n",
  cex    = 2.5
)
dev.off()
