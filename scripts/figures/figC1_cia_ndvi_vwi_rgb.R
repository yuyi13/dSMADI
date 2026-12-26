#!/usr/bin/env Rscript
# Script: fig_a2_cia_ndvi_vwi_plot.R
# Objective: Plot monthly CIA Landsat NDVI, VWI, and true-colour panels in a 3 x 12 layout and export a separate legend figure.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-03-26
# Last updated: 2026-08-25
# Inputs: Monthly NDVI, VWI, and true-colour GeoTIFFs in /g/data/ym05/agri_drought/8_d1650_data/monthly
# Outputs: CIA monthly panel and legend PNGs in /g/data/ym05/agri_drought/figures/SMADI_local
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au/fig_a2_cia_ndvi_vwi_plot.R
# Dependencies: R packages ncdf4, terra, raster, pals

source("/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R")

suppressPackageStartupMessages({
    library(ncdf4)
    library(terra)
    library(raster)
    library(pals)
})

doi = seq(as.Date("2019-07-01"), as.Date("2020-06-01"), by = "month")
month_labels = format(doi, "%b")
yanco_ext = ext(146.07, 146.11, -34.74, -34.70)

path_ndvi = "/g/data/ym05/agri_drought/8_d1650_data/monthly/ndvi"
path_vwi = "/g/data/ym05/agri_drought/8_d1650_data/monthly/vwi"
path_rgb = "/g/data/ym05/agri_drought/8_d1650_data/monthly/rgb"
rgb_stretch_quantiles = c(0.01, 0.99)

out_png = "/g/data/ym05/agri_drought/figures/SMADI_local/CIA_monthly_ndvi_vwi_truecolour_landsat_201907_202006.png"
out_legend = "/g/data/ym05/agri_drought/figures/SMADI_local/CIA_monthly_ndvi_vwi_legend_landsat.png"

plot_blank_panel = function() {
    plot.new()
    box()
}

set_panel_par = function(show_top_label = FALSE, show_left_label = FALSE) {
    par(
        mar = c(0.2, if (show_left_label) 3 else 0.2, if (show_top_label) 3 else 0.2, 0.2),
        family = "Arial",
        xaxs = "i",
        yaxs = "i"
    )
}

annotate_panel = function(top_label = NULL, left_label = NULL) {
    if (!is.null(top_label)) {
        mtext(top_label, side = 3, line = 0.2, cex = 1.2, font = 2)
    }

    if (!is.null(left_label)) {
        mtext(left_label, side = 2, line = 0.5, cex = 1.2, font = 2, las = 0)
    }
}

plot_value_panel = function(path, extent_obj, palette_vals, limits) {
    if (!file.exists(path)) {
        plot_blank_panel()
        return(invisible(NULL))
    }

    rst = try(crop(rast(path), extent_obj), silent = TRUE)
    if (inherits(rst, "try-error")) {
        plot_blank_panel()
        return(invisible(NULL))
    }

    vals = values(rst, mat = FALSE)
    if (!length(vals) || all(!is.finite(vals))) {
        plot_blank_panel()
        return(invisible(NULL))
    }

    image(
        raster(rst),
        col = palette_vals,
        zlim = limits,
        xlab = NA,
        ylab = NA,
        xaxt = "n",
        yaxt = "n"
    )
}

plot_rgb_panel = function(path, extent_obj) {
    if (!file.exists(path)) {
        plot_blank_panel()
        return(invisible(NULL))
    }

    rst = try(crop(rast(path), extent_obj), silent = TRUE)
    if (inherits(rst, "try-error")) {
        plot_blank_panel()
        return(invisible(NULL))
    }

    if (nlyr(rst) < 3) {
        plot_blank_panel()
        return(invisible(NULL))
    }

    rst = clamp(rst, lower = 0, upper = 0.3, values = TRUE)
    rst = stretch(
        rst,
        minv = 0,
        maxv = 255,
        minq = rgb_stretch_quantiles[1],
        maxq = rgb_stretch_quantiles[2]
    )

    rgb_vals = values(rst, mat = TRUE)
    valid_cells = stats::complete.cases(rgb_vals)

    if (!any(valid_cells)) {
        plot_blank_panel()
        return(invisible(NULL))
    }

    rgb_hex = rep(NA_character_, nrow(rgb_vals))
    rgb_hex[valid_cells] = rgb(
        rgb_vals[valid_cells, 1],
        rgb_vals[valid_cells, 2],
        rgb_vals[valid_cells, 3],
        maxColorValue = 255
    )

    colour_table = unique(rgb_hex[valid_cells])
    rgb_index = rep(NA_integer_, length(rgb_hex))
    rgb_index[valid_cells] = match(rgb_hex[valid_cells], colour_table)

    index_rst = rst[[1]]
    values(index_rst) = rgb_index

    image(
        raster(index_rst),
        col = colour_table,
        breaks = seq(0.5, length(colour_table) + 0.5, by = 1),
        xlab = NA,
        ylab = NA,
        xaxt = "n",
        yaxt = "n"
    )
}

plot_legend_bar = function(palette_vals, limits, label) {
    legend_vals = seq(limits[1], limits[2], length.out = 256)
    legend_matrix = matrix(rep(legend_vals, 2), ncol = 2)
    bar_y = c(0.42, 0.58)

    plot.new()
    plot.window(xlim = limits, ylim = c(0, 1), xaxs = "i", yaxs = "i")
    image(
        x = legend_vals,
        y = bar_y,
        z = legend_matrix,
        col = palette_vals,
        xlab = "",
        ylab = "",
        xaxt = "n",
        yaxt = "n",
        add = TRUE,
        useRaster = TRUE
    )
    rect(limits[1], bar_y[1], limits[2], bar_y[2])
    axis(1, cex.axis = 1.6)
    mtext(label, side = 3, line = 0.3, cex = 1.6)
}

png(out_png, width = 4800, height = 1250)
layout(matrix(1:36, nrow = 3, byrow = FALSE))

for (k in seq_along(doi)) {
    month_stamp = format(doi[k], "%Y%m")
    ndvi_file = file.path(path_ndvi, paste0("NDVI_Landsat_monthly_", month_stamp, ".tif"))
    vwi_file = file.path(path_vwi, paste0("VWI_Landsat_monthly_", month_stamp, ".tif"))
    rgb_file = file.path(path_rgb, paste0("TrueColour_Landsat_monthly_", month_stamp, ".tif"))

    set_panel_par(show_top_label = FALSE, show_left_label = FALSE)
    plot_value_panel(ndvi_file, yanco_ext, spectralRamp(64), c(0, 1))
    #annotate_panel(top_label = FALSE, left_label = if (k == 1) "NDVI" else NULL)

    set_panel_par(show_left_label = FALSE)
    plot_value_panel(vwi_file, yanco_ext, spectralRamp(64), c(-0.6, 0.6))
    #annotate_panel(left_label = if (k == 1) "VWI" else NULL)

    set_panel_par(show_left_label = FALSE)
    plot_rgb_panel(rgb_file, yanco_ext)
    #annotate_panel(left_label = if (k == 1) "RGB" else NULL)
}

dev.off()

png(out_legend, width = 800, height = 200)
layout(matrix(1:2, ncol = 2, byrow = TRUE))
par(mar = c(3.5, 2.5, 2.0, 2.5), family = "Arial")
plot_legend_bar(spectralRamp(64), c(0, 1), "NDVI")
plot_legend_bar(spectralRamp(64), c(-0.6, 0.6), "VWI")
dev.off()

message("Saved figure: ", out_png)
message("Saved legend: ", out_legend)
