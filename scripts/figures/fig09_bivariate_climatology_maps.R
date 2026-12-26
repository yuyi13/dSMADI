#!/usr/bin/env Rscript
# Script: fig_13_spatial_var_v3.R
# Objective: Render separate three-site climatology bivariate map, zoom-in map, and legend figures for Ridgefield, Whroo, and Yanco.
# Author: Yi Yu (yi.yu.phd@gmail.com)
# Created: 2026-03-28
# Last updated: 2026-08-25
# Inputs: /g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv; per-site climatology GeoTIFFs in /g/data/ym05/agri_drought/5_spatial_stats/spatial_var_local.
# Outputs: /g/data/ym05/agri_drought/figures/climatology_bivariate_raster_3sites_3x3_v3.png; /g/data/ym05/agri_drought/figures/climatology_bivariate_raster_3sites_3x3_v3_legend.png.
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au/fig_13_spatial_var_v3.R
# Dependencies: R packages ncdf4, terra, raster, fields, ggsci; base R graphics.

suppressPackageStartupMessages({
    library(ncdf4)
    library(terra)
    library(raster)
    library(fields)
    library(ggsci)
})

## -------------------------------------------------
## CONFIG
## -------------------------------------------------
sites_csv = "/g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv"
spatial_var_dir = "/g/data/ym05/agri_drought/5_spatial_stats/spatial_var_local"
fig_out_dir = "/g/data/ym05/agri_drought/figures"

site_ids_keep = c("RIG", "WHR", "YNC")
n_bivar_classes = 3L
zoom_ext_lookup = list(
    Ridgefield = terra::ext(116.95, 117.05, -32.5, -32.4),
    Whroo = terra::ext(144.6, 144.7, -36.5, -36.4),
    Yanco = terra::ext(146.05, 146.15, -34.75, -34.65)
)

output_png = file.path(
    fig_out_dir,
    sprintf("climatology_bivariate_raster_%dsites_%dx%d_v3.png",
            length(site_ids_keep), n_bivar_classes, n_bivar_classes)
)
legend_png = file.path(
    fig_out_dir,
    sprintf("climatology_bivariate_raster_%dsites_%dx%d_v3_legend.png",
            length(site_ids_keep), n_bivar_classes, n_bivar_classes)
)

SCICOL = pal_nejm("default", alpha = 0.8)(8)
COL_ESI = SCICOL[2]
COL_DSMADI = SCICOL[1]
COL_LOW = "#FFFFFF"

## -------------------------------------------------
## HELPERS
## -------------------------------------------------
read_named_column = function(df, candidate_names, value_name) {
    colnames_lower = tolower(colnames(df))
    for (candidate_name in candidate_names) {
        if (candidate_name %in% colnames_lower) {
            return(colnames(df)[which(colnames_lower == candidate_name)[1]])
        }
    }
    stop(sprintf("No %s column found in sites CSV.", value_name))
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
    pmax(1L, pmin(n_classes, as.integer(cls)))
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

plot_empty_panel = function(label_text) {
    par(family = "Arial", mar = c(0.08, 0.08, 0.8, 0.08), xaxs = "i", yaxs = "i")
    plot.new()
    text(0.03, 0.98, label_text, adj = c(0, 1), xpd = NA, cex = 0.95)
    box()
}

draw_zoom_box = function(zoom_extent,
                         line_lwd = 4) {
    rect(zoom_extent[1], zoom_extent[3], zoom_extent[2], zoom_extent[4], lwd = line_lwd)
}

draw_zoom_links = function(full_extent,
                           zoom_extent,
                           line_lwd = 4) {
    lines(c(full_extent[1], zoom_extent[1]),
          c(full_extent[3], zoom_extent[3]),
          lty = 2,
          lwd = line_lwd)
    lines(c(full_extent[2], zoom_extent[2]),
          c(full_extent[3], zoom_extent[3]),
          lty = 2,
          lwd = line_lwd)
}

plot_site_bivariate = function(site_label,
                               panel_tag,
                               x_path,
                               y_path,
                               palette_info,
                               n_classes,
                               crop_extent = NULL,
                               zoom_extent = NULL,
                               show_zoom_links = FALSE,
                               title_text = NULL) {
    top_margin = if (is.null(title_text)) 0.2 else 2.0
    par(family = "Arial", mar = c(0.2, 0.2, top_margin, 0.2), xaxs = "i", yaxs = "i")

    if (is.na(x_path) || is.na(y_path) || !file.exists(x_path) || !file.exists(y_path)) {
        plot_empty_panel(paste0("(", panel_tag, ") ", site_label, "\nMissing raster"))
        return(invisible(NULL))
    }

    r_x = rast(x_path)
    r_y = rast(y_path)
    r_bivar = try(build_bivariate_raster(r_x, r_y, n_classes), silent = TRUE)

    if (inherits(r_bivar, "try-error")) {
        plot_empty_panel(paste0("(", panel_tag, ") ", site_label, "\nGeometry mismatch"))
        return(invisible(NULL))
    }

    bivar_vals = values(r_bivar, mat = FALSE)
    if (!any(is.finite(bivar_vals))) {
        plot_empty_panel(paste0("(", panel_tag, ") ", site_label, "\nNo overlapping data"))
        return(invisible(NULL))
    }

    full_extent = ext(r_bivar)
    r_plot = if (is.null(crop_extent)) r_bivar else terra::crop(r_bivar, crop_extent)
    plot_vals = values(r_plot, mat = FALSE)
    if (!any(is.finite(plot_vals))) {
        plot_empty_panel(paste0("(", panel_tag, ") ", site_label, "\nNo zoomed data"))
        return(invisible(NULL))
    }

    r_plot_legacy = raster::raster(r_plot)
    raster::image(r_plot_legacy,
                  col = palette_info$vector,
                  breaks = seq(0.5, n_classes * n_classes + 0.5, by = 1),
                  axes = FALSE,
                  xlab = "",
                  ylab = "",
                  xaxs = "i",
                  yaxs = "i",
                  useRaster = TRUE,
                  maxpixels = raster::ncell(r_plot_legacy))

    if (!is.null(zoom_extent)) {
        draw_zoom_box(zoom_extent = zoom_extent)
    }

    if (isTRUE(show_zoom_links) && !is.null(zoom_extent)) {
        draw_zoom_links(full_extent = full_extent,
                        zoom_extent = zoom_extent)
    }

    if (!is.null(title_text)) {
        mtext(title_text,
              side = 3,
              line = 0.1,
              adj = 0,
              cex = 0.95)
    }
    box()
}

plot_bivariate_legend = function(palette_matrix,
                                 x_lab = "ESI",
                                 y_lab = "dSMADI") {
    par(family = "Arial", mar = c(0.5, 0.5, 0.5, 0.5), xpd = NA)
    plot.new()
    plot.window(xlim = c(-0.22, 1.06), ylim = c(-0.24, 1.02), xaxs = "i", yaxs = "i")

    n_classes = nrow(palette_matrix)
    x0 = 0.18
    y0 = 0.16
    legend_w = 0.54
    legend_h = 0.54
    cell_w = legend_w / n_classes
    cell_h = legend_h / n_classes

    text(x0, 0.94, "Bivariate legend", adj = c(0, 1), cex = 1.25)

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

    arrows(x0, y0 - 0.11, x0 + legend_w, y0 - 0.11,
           length = 0.08, lwd = 1.4, xpd = NA)
    text(x0, y0 - 0.16, "Low", adj = c(0, 1), cex = 1.0)
    text(x0 + legend_w, y0 - 0.16, "High", adj = c(1, 1), cex = 1.0)
    text(x0 + legend_w / 2, y0 - 0.23, x_lab, cex = 1.05)

    arrows(x0 - 0.10, y0, x0 - 0.10, y0 + legend_h,
           length = 0.08, lwd = 1.4, xpd = NA)
    text(x0 - 0.15, y0, "Low", srt = 90, adj = c(0, 0.5), cex = 1.0)
    text(x0 - 0.15, y0 + legend_h, "High", srt = 90, adj = c(1, 0.5), cex = 1.0)
    text(x0 - 0.24, y0 + legend_h / 2, y_lab, srt = 90, cex = 1.05)
}

render_bivariate_figure = function(site_panels,
                                   output_png,
                                   palette_info,
                                   n_classes) {
    if (!dir.exists(dirname(output_png))) {
        dir.create(dirname(output_png), recursive = TRUE)
    }

    png(output_png, width = 1500, height = 1000, bg = "white")
    on.exit(dev.off(), add = TRUE)

    layout(matrix(1:6, nrow = 2, byrow = TRUE))
    par(family = "Arial", bg = "white", oma = c(0, 0, 0, 0))

    for (i in seq_along(site_panels)) {
        panel = site_panels[[i]]
        plot_site_bivariate(site_label = panel$label,
                            panel_tag = letters[i],
                            x_path = panel$x_path,
                            y_path = panel$y_path,
                            palette_info = palette_info,
                            n_classes = n_classes,
                            zoom_extent = panel$zoom_extent,
                            show_zoom_links = TRUE)
    }

    for (i in seq_along(site_panels)) {
        panel = site_panels[[i]]
        plot_site_bivariate(site_label = panel$label,
                            panel_tag = letters[i + length(site_panels)],
                            x_path = panel$x_path,
                            y_path = panel$y_path,
                            palette_info = palette_info,
                            n_classes = n_classes,
                            crop_extent = panel$zoom_extent)
    }
}

render_bivariate_legend_png = function(output_png,
                                       palette_info,
                                       x_lab = "ESI",
                                       y_lab = "dSMADI") {
    if (!dir.exists(dirname(output_png))) {
        dir.create(dirname(output_png), recursive = TRUE)
    }

    png(output_png, width = 450, height = 450, bg = "white")
    on.exit(dev.off(), add = TRUE)
    plot_bivariate_legend(palette_info$matrix, x_lab = x_lab, y_lab = y_lab)
}

## -------------------------------------------------
## BUILD SITE LIST
## -------------------------------------------------
if (!file.exists(sites_csv)) stop("Sites CSV not found: ", sites_csv)

sites_df = read.csv(sites_csv, stringsAsFactors = FALSE, check.names = FALSE)
if (!nrow(sites_df)) stop("Sites CSV is empty.")

site_name_col = read_named_column(sites_df, c("site", "sitename", "name"), "site name")
site_id_col = read_named_column(sites_df, c("siteid"), "site ID")

site_lookup = unique(data.frame(
    site_name = as.character(sites_df[[site_name_col]]),
    site_id = as.character(sites_df[[site_id_col]]),
    stringsAsFactors = FALSE
))

site_match_idx = match(site_ids_keep, site_lookup$site_id)
if (anyNA(site_match_idx)) {
    missing_ids = paste(site_ids_keep[is.na(site_match_idx)], collapse = ", ")
    stop("Missing requested site IDs in sites CSV: ", missing_ids)
}

site_lookup = site_lookup[site_match_idx, , drop = FALSE]

palette_info = build_bivariate_palette(n_bivar_classes,
                                       col_x = COL_ESI,
                                       col_y = COL_DSMADI,
                                       low_col = COL_LOW)

site_panels_clim = lapply(seq_len(nrow(site_lookup)), function(i) {
    site_name = site_lookup$site_name[i]
    site_id = site_lookup$site_id[i]
    site_dir = file.path(spatial_var_dir, site_name)
    zoom_extent = zoom_ext_lookup[[site_name]]
    if (is.null(zoom_extent)) {
        stop("Missing zoom extent for site: ", site_name)
    }

    list(
        site = site_name,
        site_id = site_id,
        label = sprintf("%s (%s)", site_name, site_id),
        zoom_extent = zoom_extent,
        x_path = file.path(site_dir, "ESI_climatology_median.tif"),
        y_path = file.path(site_dir, "dSMADI_climatology_median.tif")
    )
})

## -------------------------------------------------
## RENDER FIGURE
## -------------------------------------------------
render_bivariate_figure(site_panels_clim,
                        output_png = output_png,
                        palette_info = palette_info,
                        n_classes = n_bivar_classes)
message("Saved climatology bivariate figure: ", output_png)

render_bivariate_legend_png(output_png = legend_png,
                            palette_info = palette_info,
                            x_lab = "ESI",
                            y_lab = "dSMADI")
message("Saved climatology bivariate legend: ", legend_png)
