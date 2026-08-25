#!/usr/bin/env Rscript
# Script: fig_15.2_relaimpo_legends.R
# Objective: Export the ternary legend and two-panel relative-importance histograms for continental and agricultural domains.
# Author: Yi Yu (yi.yu.phd@gmail.com)
# Created: 2026-03-04
# Last updated: 2026-08-25
# Inputs: /g/data/ym05/agri_drought/5_spatial_stats/relative_imp_aus/rel_imp_taylor_aus_weekly_5km.nc (default) or a user-provided 3-layer NetCDF; /g/data/yx97/aus_bounds/grainbelt_bound/joined_belt.shp
# Outputs: <output_prefix>_legend.png, <output_prefix>_hist.png
# Usage: Rscript fig_15.2_relaimpo_legends.R [input_nc] [output_prefix_or_png]
# Dependencies: R packages ncdf4, terra, ggplot2, ggtern, ggsci

suppressPackageStartupMessages({
  library(ncdf4)
  library(terra)
  library(ggplot2)
  library(ggtern)
  library(ggsci)
})

default_input <- "/g/data/ym05/agri_drought/5_spatial_stats/relative_imp_aus/rel_imp_taylor_aus_weekly_5km.nc"
default_output_prefix <- "/g/data/ym05/agri_drought/figures/rel_imp_taylor_aus_weekly_5km_ternary"
grainbelt_boundary_path <- "/g/data/yx97/aus_bounds/grainbelt_bound/joined_belt.shp"

args <- commandArgs(trailingOnly = TRUE)
input_nc <- if (length(args) >= 1) args[1] else default_input
output_prefix <- if (length(args) >= 2) args[2] else default_output_prefix
output_prefix <- sub("\\.png$", "", output_prefix, ignore.case = TRUE)

output_legend_png <- paste0(output_prefix, "_legend.png")
output_hist_png <- paste0(output_prefix, "_hist.png")

for (required_path in c(input_nc, grainbelt_boundary_path)) {
  if (!file.exists(required_path)) {
    stop("Input file not found: ", required_path)
  }
}

rel_imp_stk <- suppressWarnings(rast(input_nc))
if (nlyr(rel_imp_stk) < 3) {
  stop("Input raster must contain at least 3 layers.")
}

target_names <- c("rSMCI", "rTCI", "VCI_lag")
if (all(target_names %in% names(rel_imp_stk))) {
  rel_imp_stk <- rel_imp_stk[[target_names]]
} else {
  rel_imp_stk <- rel_imp_stk[[1:3]]
  names(rel_imp_stk) <- target_names
}

SCICOL_TERN <- pal_nejm("default", alpha = 1)(8)
component_cols <- c(
  rSMCI = SCICOL_TERN[2],
  rTCI = "firebrick1",
  VCI_lag = SCICOL_TERN[7]
)
channel_rgb <- t(col2rgb(component_cols[c("rTCI", "VCI_lag", "rSMCI")])) / 255

mix_rgb_hex <- function(r_chan, g_chan, b_chan) {
  r_out <- r_chan * channel_rgb[1, 1] + g_chan * channel_rgb[2, 1] + b_chan * channel_rgb[3, 1]
  g_out <- r_chan * channel_rgb[1, 2] + g_chan * channel_rgb[2, 2] + b_chan * channel_rgb[3, 2]
  b_out <- r_chan * channel_rgb[1, 3] + g_chan * channel_rgb[2, 3] + b_chan * channel_rgb[3, 3]
  rgb(
    red = pmin(1, pmax(0, r_out)),
    green = pmin(1, pmax(0, g_out)),
    blue = pmin(1, pmax(0, b_out))
  )
}

triangle_df <- function(n = 350) {
  y_max <- sqrt(3) / 2
  x_seq <- seq(0, 1, length.out = n)
  y_seq <- seq(0, y_max, length.out = n)
  grid_df <- expand.grid(x = x_seq, y = y_seq)

  p_top <- grid_df$y / y_max
  p_right <- grid_df$x - 0.5 * p_top
  p_left <- 1 - p_top - p_right

  keep <- p_top >= 0 & p_left >= 0 & p_right >= 0 &
    p_top <= 1 & p_left <= 1 & p_right <= 1

  tri_df <- grid_df[keep, , drop = FALSE]
  tri_df$rSMCI <- p_top[keep]
  tri_df$rTCI <- p_left[keep]
  tri_df$VCI_lag <- p_right[keep]
  tri_df$hex <- mix_rgb_hex(r_chan = tri_df$rTCI, g_chan = tri_df$VCI_lag, b_chan = tri_df$rSMCI)
  tri_df
}

legend_df <- triangle_df()

legend_plot <- ggtern(
  legend_df,
  aes(x = rTCI, y = rSMCI, z = VCI_lag, color = hex)
) +
  geom_point(shape = 15, size = 0.55, stroke = 0) +
  scale_color_identity() +
  labs(x = "rTCI", y = "rSMCI", z = expression(VCI[lag])) +
  theme_bw(base_size = 25, base_family = "Arial") +
  theme_nogrid() +
  theme_noticks() +
  theme(
    text = element_text(family = "Arial"),
    legend.position = "none",
    axis.title = element_text(size = 25, face = "bold", color = "black"),
    axis.text = element_text(size = 25, color = "black"),
    tern.axis.title = element_text(size = 25, face = "bold", color = "black"),
    tern.axis.text = element_text(size = 25, color = "black"),
    tern.axis.line = element_line(color = "black", linewidth = 0.6),
    tern.axis.hshift = 0.06,
    tern.axis.vshift = 0.06,
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(t = 18, r = 32, b = 22, l = 26)
  )

convert_ternary_tick_labels <- function(grob) {
  tick_label_map <- c(
    "20" = "0.2",
    "40" = "0.4",
    "60" = "0.6",
    "80" = "0.8",
    "100" = "1.0"
  )

  if (inherits(grob, "text") && is.character(grob$label) &&
      length(grob$label) > 0 && all(grob$label %in% names(tick_label_map))) {
    grob$label <- unname(tick_label_map[grob$label])
  }

  if (!is.null(grob$grobs)) {
    grob$grobs <- lapply(grob$grobs, convert_ternary_tick_labels)
  }

  if (!is.null(grob$children)) {
    grob$children <- lapply(grob$children, convert_ternary_tick_labels)
  }

  grob
}

extract_component_values <- function(rst) {
  vals_list <- lapply(seq_len(nlyr(rst)), function(i) {
    vals <- values(rst[[i]], mat = FALSE)
    vals[is.finite(vals)]
  })
  names(vals_list) <- names(rst)
  vals_list
}

create_dist_data <- function(stk, ag_shp) {
  ag_stk <- mask(stk, ag_shp)
  list(
    continental = extract_component_values(stk),
    agricultural = extract_component_values(ag_stk)
  )
}

plot_distribution <- function(data, title_txt, panel_tag, fill_cols, breaks = 30) {
  if (any(vapply(data, length, integer(1)) == 0)) {
    plot.new()
    plot.window(xlim = c(0, 1), ylim = c(0, 1))
    box()
    text(0.1, 0.95, panel_tag, adj = c(0, 1), cex = 1.2)
    text(0.5, 0.95, title_txt, font = 2, cex = 1.2)
    text(0.5, 0.5, "No valid data", cex = 1.2)
    return(invisible(NULL))
  }

  all_data <- unlist(data, use.names = FALSE)
  data_range <- range(all_data, na.rm = TRUE)
  if (!is.finite(data_range[1]) || !is.finite(data_range[2]) || diff(data_range) == 0) {
    data_range <- c(0, max(0.8, data_range[2] + 0.01))
  }

  break_points <- seq(data_range[1], data_range[2], length.out = breaks + 1)
  hist_list <- lapply(data, function(vals) hist(vals, breaks = break_points, plot = FALSE))
  y_max <- max(unlist(lapply(hist_list, function(hist_obj) hist_obj$counts)), na.rm = TRUE)

  hist(
    data[[1]],
    breaks = break_points,
    main = "",
    xlab = "",
    ylab = "Number of Pixels",
    xlim = c(0, 0.8),
    ylim = c(0, y_max * 1.05),
    col = fill_cols[1],
    border = "black",
    lwd = 0.5,
    freq = TRUE,
    cex.axis = 1.2,
    cex.main = 1.2,
    cex.lab = 1.2
  )

  if (length(data) > 1) {
    for (i in 2:length(data)) {
      hist(
        data[[i]],
        breaks = break_points,
        add = TRUE,
        col = fill_cols[i],
        border = "black",
        lwd = 0.5,
        freq = TRUE
      )
    }
  }

  legend(
    "topright",
    legend = c("rSMCI", "rTCI", expression(VCI[lag])),
    fill = fill_cols,
    border = "black",
    bty = "n",
    cex = 1.2
  )
  
  box()
  usr <- par("usr")
  text(
    x = usr[1] + 0.05 * diff(usr[1:2]),
    y = usr[4] - 0.05 * diff(usr[3:4]),
    labels = paste0(panel_tag, ' ', title_txt),
    adj = c(0, 1),
    cex = 1.2
  )
}

grainbelt_boundary <- suppressWarnings(vect(grainbelt_boundary_path))
rel_imp_crs <- crs(rel_imp_stk, proj = TRUE)
if (nzchar(rel_imp_crs) && !same.crs(grainbelt_boundary, rel_imp_crs)) {
  grainbelt_boundary <- project(grainbelt_boundary, rel_imp_crs)
}

out_dir <- dirname(output_prefix)
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

legend_grob <- suppressWarnings(ggplotGrob(legend_plot))
legend_grob <- convert_ternary_tick_labels(legend_grob)

png(filename = output_legend_png, width = 1200, height = 1200, res = 200, bg = "white", type = "cairo")
suppressWarnings({
  grid::grid.newpage()
  grid::grid.draw(legend_grob)
})
dev.off()

dist_data <- create_dist_data(rel_imp_stk, grainbelt_boundary)
SCICOL_HIST <- pal_nejm("default", alpha = 0.4)(8)
hist_fill_cols <- unname(SCICOL_HIST[c("rSMCI" = 2, "rTCI" = 1, "VCI_lag" = 7)])

png(filename = output_hist_png, width = 400, height = 800, bg = "white")
par(family = "Arial", mfrow = c(2, 1), mar = c(2, 4, 2, 0.5), cex = 1.5)

plot_distribution(
  data = dist_data$continental,
  title_txt = "AUS",
  panel_tag = "(b)",
  fill_cols = hist_fill_cols
)

plot_distribution(
  data = dist_data$agricultural,
  title_txt = "WSZ",
  panel_tag = "(c)",
  fill_cols = hist_fill_cols
)

dev.off()

message("Saved legend figure to: ", output_legend_png)
message("Saved histogram figure to: ", output_hist_png)
