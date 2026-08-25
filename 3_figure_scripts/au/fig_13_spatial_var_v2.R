#!/usr/bin/env Rscript
# Script: fig_13_spatial_var_v2.R
# Objective: Render 12-site bivariate raster small multiples for climatology and spatial variability using within-site low-to-high classes.
# Author: Yi Yu (yi.yu.phd@gmail.com)
# Created: 2026-03-25
# Last updated: 2026-08-25
# Inputs: /g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv; per-site climatology and spatial-SD GeoTIFFs in /g/data/ym05/agri_drought/5_spatial_stats/spatial_var_local.
# Outputs: Separate PNG map and legend figures in /g/data/ym05/agri_drought/figures for climatology and spatial variability bivariate maps.
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au/fig_13_spatial_var_v2.R
# Dependencies: R packages ncdf4, terra, ggsci; base R graphics.

suppressPackageStartupMessages({
    library(ncdf4)
    library(terra)
    library(ggsci)
})

## -------------------------------------------------
## CONFIG
## -------------------------------------------------
sites_csv = "/g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv"
spatial_var_dir = "/g/data/ym05/agri_drought/5_spatial_stats/spatial_var_local"
fig_out_dir = "/g/data/ym05/agri_drought/figures"

n_sites_plot = 12L
n_bivar_classes = 3L        # Easy-to-tune bivariate grid size (e.g., 3L, 4L, 5L)
sd_window_label = "11x11"   # Explicit spatial-SD layer to use for the variability figure

clim_base = sprintf("climatology_bivariate_raster_%dsites_%dx%d",
                    n_sites_plot, n_bivar_classes, n_bivar_classes)
sd_base = sprintf("climatology_SD_bivariate_raster_%dsites_%s_%dx%d",
                  n_sites_plot, sd_window_label, n_bivar_classes, n_bivar_classes)

png_clim = file.path(fig_out_dir, paste0(clim_base, ".png"))
png_clim_legend = file.path(fig_out_dir, paste0(clim_base, "_legend.png"))
png_sd = file.path(fig_out_dir, paste0(sd_base, ".png"))
png_sd_legend = file.path(fig_out_dir, paste0(sd_base, "_legend.png"))

SCICOL = pal_nejm("default", alpha = 0.8)(8)
COL_ESI = SCICOL[2]
COL_DSMADI = SCICOL[1]
COL_LOW = "#FFFFFF"

## -------------------------------------------------
## HELPERS
## -------------------------------------------------
read_site_column = function(df) {
    colnames_lower = tolower(colnames(df))
    if ("site" %in% colnames_lower) {
        return(colnames(df)[which(colnames_lower == "site")[1]])
    }
    if ("sitename" %in% colnames_lower) {
        return(colnames(df)[which(colnames_lower == "sitename")[1]])
    }
    if ("name" %in% colnames_lower) {
        return(colnames(df)[which(colnames_lower == "name")[1]])
    }
    stop("No site/sitename/name column found in sites CSV.")
}

rgba_to_hex = function(rgba_vec) {
    rgb(rgba_vec[1], rgba_vec[2], rgba_vec[3], alpha = rgba_vec[4])
}

mix_colours_rgba = function(col_a, col_b, weight_b = 0.5) {
    rgba_a = col2rgb(col_a, alpha = TRUE) / 255
    rgba_b = col2rgb(col_b, alpha = TRUE) / 255
    rgba_mix = (1 - weight_b) * rgba_a + weight_b * rgba_b
    rgba_to_hex(rgba_mix)
}

build_bivariate_palette = function(n_classes,
                                   col_x,
                                   col_y,
                                   low_col = "#FFFFFF") {
    if (n_classes < 2L) stop("n_classes must be >= 2.")

    col_high_high = mix_colours_rgba(col_x, col_y, weight_b = 0.5)

    rgba_ll = col2rgb(low_col, alpha = TRUE) / 255
    rgba_lh = col2rgb(col_x, alpha = TRUE) / 255
    rgba_hl = col2rgb(col_y, alpha = TRUE) / 255
    rgba_hh = col2rgb(col_high_high, alpha = TRUE) / 255

    col_mat = matrix(NA_character_, nrow = n_classes, ncol = n_classes)
    for (iy in seq_len(n_classes)) {
        wy = (iy - 1) / (n_classes - 1)
        for (ix in seq_len(n_classes)) {
            wx = (ix - 1) / (n_classes - 1)
            rgba_out =
                (1 - wx) * (1 - wy) * rgba_ll +
                wx * (1 - wy) * rgba_lh +
                (1 - wx) * wy * rgba_hl +
                wx * wy * rgba_hh
            col_mat[iy, ix] = rgba_to_hex(rgba_out)
        }
    }

    list(matrix = col_mat, vector = as.vector(t(col_mat)))
}

rank_to_class = function(values_vec, n_classes) {
    n_vals = length(values_vec)
    if (n_vals == 0L) return(integer(0))
    if (n_vals == 1L) return(as.integer(ceiling(n_classes / 2)))

    ranks = rank(values_vec, ties.method = "average", na.last = "keep")
    scaled = (ranks - 1) / (n_vals - 1)
    cls = floor(scaled * n_classes) + 1L
    cls = pmax(1L, pmin(n_classes, as.integer(cls)))
    cls
}

build_bivariate_raster = function(r_x, r_y, n_classes) {
    if (!compareGeom(r_x, r_y, stopOnError = FALSE)) {
        stop("Rasters are not aligned and cannot be combined into a bivariate map.")
    }

    x_vals = values(r_x, mat = FALSE)
    y_vals = values(r_y, mat = FALSE)
    valid_idx = which(is.finite(x_vals) & is.finite(y_vals))

    out_vals = rep(NA_integer_, length(x_vals))
    if (!length(valid_idx)) {
        out_r = r_x[[1]]
        values(out_r) = out_vals
        return(out_r)
    }

    x_cls = rank_to_class(x_vals[valid_idx], n_classes)
    y_cls = rank_to_class(y_vals[valid_idx], n_classes)
    out_vals[valid_idx] = (y_cls - 1L) * n_classes + x_cls

    out_r = r_x[[1]]
    values(out_r) = out_vals
    out_r
}

pick_sd_file = function(site_dir, prefix, window_label = NULL) {
    if (!is.null(window_label) && nzchar(window_label)) {
        exact_file = file.path(site_dir, sprintf("%s_clim_SD_%s.tif", prefix, window_label))
        if (file.exists(exact_file)) return(exact_file)
        warning(sprintf("[%s] Missing requested %s SD file for window %s; falling back to first available match.",
                        basename(site_dir), prefix, window_label))
    }

    all_files = sort(list.files(site_dir,
                                pattern = paste0("^", prefix, "_clim_SD_.*\\.tif$"),
                                full.names = TRUE))
    if (!length(all_files)) return(NA_character_)
    all_files[1]
}

plot_empty_panel = function(label_text) {
    plot.new()
    text(0.5, 0.55, label_text, cex = 1.0)
    box()
}

plot_site_bivariate = function(site_name,
                               panel_tag,
                               x_path,
                               y_path,
                               palette_info,
                               n_classes) {
    par(family = "Arial", mar = c(0.3, 0.3, 1.4, 0.3))

    if (is.na(x_path) || is.na(y_path) || !file.exists(x_path) || !file.exists(y_path)) {
        plot_empty_panel(paste0("(", panel_tag, ") ", site_name, "\nMissing raster"))
        return(invisible(NULL))
    }

    r_x = rast(x_path)
    r_y = rast(y_path)
    r_bivar = try(build_bivariate_raster(r_x, r_y, n_classes), silent = TRUE)

    if (inherits(r_bivar, "try-error")) {
        plot_empty_panel(paste0("(", panel_tag, ") ", site_name, "\nGeometry mismatch"))
        return(invisible(NULL))
    }

    bivar_vals = values(r_bivar, mat = FALSE)
    if (!any(is.finite(bivar_vals))) {
        plot_empty_panel(paste0("(", panel_tag, ") ", site_name, "\nNo overlapping data"))
        return(invisible(NULL))
    }

    plot(r_bivar,
         type = "classes",
         breaks = seq(0.5, n_classes * n_classes + 0.5, by = 1),
         col = palette_info$vector,
         legend = FALSE,
         axes = FALSE,
         box = FALSE,
         mar = par("mar"))
    mtext(sprintf("(%s) %s", panel_tag, site_name), side = 3, line = 0.1, adj = 0, cex = 0.95)
    box()
}

plot_bivariate_legend = function(palette_matrix,
                                 x_lab = "ESI",
                                 y_lab = "dSMADI") {
    par(family = "Arial", mar = c(0, 0, 0, 0))
    plot.new()
    plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")

    n_classes = nrow(palette_matrix)
    x0 = 0.28
    y0 = 0.14
    legend_w = 0.44
    legend_h = 0.44
    cell_w = legend_w / n_classes
    cell_h = legend_h / n_classes

    for (iy in seq_len(n_classes)) {
        for (ix in seq_len(n_classes)) {
            rect(x0 + (ix - 1) * cell_w,
                 y0 + (iy - 1) * cell_h,
                 x0 + ix * cell_w,
                 y0 + iy * cell_h,
                 col = palette_matrix[iy, ix],
                 border = NA)
        }
    }
    rect(x0, y0, x0 + legend_w, y0 + legend_h, border = "grey30", lwd = 0.8)

    arrows(x0, y0 - 0.06, x0 + legend_w, y0 - 0.06,
           length = 0.08, lwd = 1.5, xpd = NA)
    text(x0, y0 - 0.11, "Low", adj = c(0, 1), cex = 0.95)
    text(x0 + legend_w, y0 - 0.11, "High", adj = c(1, 1), cex = 0.95)
    text(x0 + legend_w / 2, y0 - 0.18, x_lab, cex = 1.0)

    arrows(x0 - 0.06, y0, x0 - 0.06, y0 + legend_h,
           length = 0.08, lwd = 1.5, xpd = NA)
    text(x0 - 0.11, y0, "Low", srt = 90, adj = c(0, 0.5), cex = 0.95)
    text(x0 - 0.11, y0 + legend_h, "High", srt = 90, adj = c(1, 0.5), cex = 0.95)
    text(x0 - 0.18, y0 + legend_h / 2, y_lab, srt = 90, cex = 1.0)
}

render_bivariate_figure = function(site_panels,
                                   output_png,
                                   palette_info,
                                   n_classes) {
    if (!dir.exists(dirname(output_png))) {
        dir.create(dirname(output_png), recursive = TRUE)
    }

    png(output_png, width = 1800, height = 1350, res = 150, bg = "white")
    on.exit(dev.off(), add = TRUE)

    layout(matrix(1:12, nrow = 3, byrow = TRUE))
    par(family = "Arial", bg = "white")

    for (i in seq_len(12L)) {
        if (i <= length(site_panels)) {
            panel = site_panels[[i]]
            plot_site_bivariate(site_name = panel$site,
                                panel_tag = letters[i],
                                x_path = panel$x_path,
                                y_path = panel$y_path,
                                palette_info = palette_info,
                                n_classes = n_classes)
        } else {
            par(family = "Arial", mar = c(0.3, 0.3, 1.4, 0.3))
            plot.new()
        }
    }
}

render_bivariate_legend_png = function(output_png,
                                       palette_info,
                                       x_lab = "ESI",
                                       y_lab = "dSMADI") {
    if (!dir.exists(dirname(output_png))) {
        dir.create(dirname(output_png), recursive = TRUE)
    }

    png(output_png, width = 700, height = 700, res = 150, bg = "white")
    on.exit(dev.off(), add = TRUE)
    plot_bivariate_legend(palette_info$matrix, x_lab = x_lab, y_lab = y_lab)
}

## -------------------------------------------------
## BUILD SITE LIST
## -------------------------------------------------
if (!file.exists(sites_csv)) stop("Sites CSV not found: ", sites_csv)

sites_df = read.csv(sites_csv, stringsAsFactors = FALSE, check.names = FALSE)
if (!nrow(sites_df)) stop("Sites CSV is empty.")

site_col = read_site_column(sites_df)
site_names = as.character(sites_df[[site_col]])
site_names = site_names[seq_len(min(n_sites_plot, length(site_names)))]

palette_info = build_bivariate_palette(n_bivar_classes,
                                       col_x = COL_ESI,
                                       col_y = COL_DSMADI,
                                       low_col = COL_LOW)

site_panels_clim = lapply(site_names, function(site_name) {
    site_dir = file.path(spatial_var_dir, site_name)
    list(site = site_name,
         x_path = file.path(site_dir, "ESI_climatology_median.tif"),
         y_path = file.path(site_dir, "dSMADI_climatology_median.tif"))
})

site_panels_sd = lapply(site_names, function(site_name) {
    site_dir = file.path(spatial_var_dir, site_name)
    list(site = site_name,
         x_path = pick_sd_file(site_dir, prefix = "ESI", window_label = sd_window_label),
         y_path = pick_sd_file(site_dir, prefix = "dSMADI", window_label = sd_window_label))
})

## -------------------------------------------------
## RENDER FIGURES
## -------------------------------------------------
render_bivariate_figure(site_panels_clim,
                        output_png = png_clim,
                        palette_info = palette_info,
                        n_classes = n_bivar_classes)
message("Saved climatology bivariate figure: ", png_clim)
render_bivariate_legend_png(png_clim_legend, palette_info, x_lab = "ESI", y_lab = "dSMADI")
message("Saved climatology bivariate legend: ", png_clim_legend)

render_bivariate_figure(site_panels_sd,
                        output_png = png_sd,
                        palette_info = palette_info,
                        n_classes = n_bivar_classes)
message("Saved variability bivariate figure: ", png_sd)
render_bivariate_legend_png(png_sd_legend, palette_info, x_lab = "ESI", y_lab = "dSMADI")
message("Saved variability bivariate legend: ", png_sd_legend)
