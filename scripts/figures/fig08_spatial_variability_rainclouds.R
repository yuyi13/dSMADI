#!/usr/bin/env Rscript
# Script: fig_13_spatial_var_vioplot.R
# Objective: Create per-site climatology histograms and rescaled spatial variability half-violin/boxplots for dSMADI and ESI.
# Author: Yi Yu
# Created: 2026-01-27
# Last updated: 2026-08-25
# Inputs: /g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv and per-site GeoTIFFs in /g/data/ym05/agri_drought/5_spatial_stats/spatial_var_local
# Outputs: PNG figures in /g/data/ym05/agri_drought/figures
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au/fig_13_spatial_var_vioplot.R
# Dependencies: R packages terra, ggsci, vioplot

suppressPackageStartupMessages({
    library(terra)
    library(ggsci)
    library(vioplot)
})

## -------------------------------------------------
## CONFIG (match spatial_variability_v3.R outputs)
## -------------------------------------------------
sites_csv       <- "/g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv"
spatial_var_dir = "/g/data/ym05/agri_drought/5_spatial_stats/spatial_var_local"

fig_out_dir    = "/g/data/ym05/agri_drought/figures"

png_hist       = file.path(fig_out_dir, "climatology_distribution_12sites.png")
png_violin     = file.path(fig_out_dir, "climatology_SD_violin_12sites.png")

## Colors (NEJM palette as in your example)
SCICOL = pal_nejm("default", alpha = 0.4)(8)
COL_CLIM = COL_SD = SCICOL[1:2]  ## for climatology distributions and SD violin plots
COL_VIOLIN_BORDER = "grey80"
COL_BOXPLOT_BORDER <- "grey20"

JITTER_AMOUNT          <- 0.12
JITTER_SAMPLE_FRACTION <- 0.0005
JITTER_ALPHA           <- 0.3
JITTER_CEX             <- 3
JITTER_LWD             <- 1.0
JITTER_SEED            <- 13

VIOLIN_WIDTH  <- 1
BOX_OFFSET    <- 0.18
BOX_WIDTH     <- 0.25
BOX_LTY       <- 1
BOX_LWD       <- 4

## -------------------------------------------------
## Helpers
## -------------------------------------------------
read_vals_safe = function(path) {
    if (!file.exists(path)) return(numeric(0))
    v = try(values(rast(path))[,1], silent = TRUE)
    if (inherits(v, "try-error")) return(numeric(0))
    v
}

range_or_na = function(x) {
    x = x[is.finite(x)]
    if (!length(x)) return(c(NA_real_, NA_real_))
    range(x, na.rm = TRUE)
}

rescale_to_unit = function(x, value_range) {
    x = x[is.finite(x)]
    if (!length(x)) return(numeric(0))
    if (any(!is.finite(value_range))) return(rep(0.5, length(x)))
    if (isTRUE(all.equal(value_range[1], value_range[2]))) return(rep(0.5, length(x)))
    (x - value_range[1]) / (value_range[2] - value_range[1])
}

sample_for_jitter <- function(x, fraction = JITTER_SAMPLE_FRACTION) {
    x = x[is.finite(x)]
    if (!length(x)) return(x)

    # Preserve a visible overlay for small datasets while sampling approximately
    # the requested fraction from larger rasters.
    sample_n <- max(1L, ceiling(length(x) * fraction))
    x[sample.int(length(x), sample_n)]
}

set_color_alpha <- function(color, alpha) {
  rgb_values <- col2rgb(color, alpha = FALSE) / 255

  rgb(red   = rgb_values[1],
      green = rgb_values[2],
      blue  = rgb_values[3],
      alpha = alpha)
}

draw_dashed_boxplot <- function(x, at) {
  x <- x[is.finite(x)]
  if (!length(x)) {
    return(invisible(NULL))
  }

  boxplot(x,
          at = at,
          add = TRUE,
          axes = FALSE,
          outline = FALSE,
          col = NA,
          border = COL_BOXPLOT_BORDER,
          boxwex = BOX_WIDTH,
          staplewex = 0.8,
          boxlty = BOX_LTY,
          whisklty = BOX_LTY,
          staplelty = BOX_LTY,
          medlty = BOX_LTY,
          boxlwd = BOX_LWD,
          whisklwd = BOX_LWD,
          staplelwd = BOX_LWD,
          medlwd = BOX_LWD)

  invisible(NULL)
}

## Given two numeric vectors, draw aligned histograms
plot_two_hists = function(x, y,
                          xlab = "",
                          xlim = NULL,
                          breaks = 30,
                          col1 = COL_CLIM[1],
                          col2 = COL_CLIM[2],
                          cex_axis = 1.6) {

    allv = c(x, y)
    if (length(allv) == 0 || all(is.na(allv))) {
        plot.new()
        text(0.5, 0.5, "No data", cex = 1.5)
        return(invisible(NULL))
    }
    allv = allv[is.finite(allv)]
    if (length(allv) == 0) {
        plot.new()
        text(0.5, 0.5, "No finite data", cex = 1.5)
        return(invisible(NULL))
    }

    brk = seq(min(allv, na.rm = TRUE), max(allv, na.rm = TRUE), length.out = breaks + 1)
    h1  = hist(x, breaks = brk, plot = FALSE, include.lowest = TRUE, right = FALSE)
    h2  = hist(y, breaks = brk, plot = FALSE, include.lowest = TRUE, right = FALSE)

    ymax = max(h1$counts, h2$counts, na.rm = TRUE)
    if (is.null(xlim)) xlim = range(allv, na.rm = TRUE)

    hist(x,
         breaks = brk,
         main = "", xlab = "", ylab = "",
         xlim = xlim,
         ylim = c(0, ymax * 1.08),
         col  = col1, border = NA,
         cex.axis = cex_axis,
         freq = TRUE)
    hist(y,
         breaks = brk,
         add = TRUE,
         col = col2, border = NA,
         freq = TRUE)

    mtext(xlab, side = 1, line = 2.4, cex = 1.4)
    box()
}

## -------------------------------------------------
## Load site list (accepts site name + siteid columns)
## -------------------------------------------------
sites_df = read.csv(sites_csv, stringsAsFactors = FALSE, check.names = FALSE)
if (!nrow(sites_df)) stop("Sites CSV is empty.")

colnames_lower = tolower(colnames(sites_df))
site_col =
    if ("site" %in% colnames_lower)        colnames(sites_df)[which(colnames_lower == "site")[1]] else
    if ("sitename" %in% colnames_lower)    colnames(sites_df)[which(colnames_lower == "sitename")[1]] else
    if ("name" %in% colnames_lower)        colnames(sites_df)[which(colnames_lower == "name")[1]] else
    stop("No site/sitename/name column found in sites CSV.")

sitename_vec = sites_df[[site_col]]
siteid_col =
    if ("siteid" %in% colnames_lower)      colnames(sites_df)[which(colnames_lower == "siteid")[1]] else
    stop("No siteid column found in sites CSV.")

siteid_vec = sites_df[[siteid_col]]
if (length(sitename_vec) < 12) warning("Fewer than 12 sites in CSV; plotting whatever is available.")

## -------------------------------------------------
## FIGURE 1: Climatology distributions per site (3x4 + legend row)
## -------------------------------------------------
png(png_hist, width = 1600, height = 1400)
layout_mat = rbind(c(1, 2, 3, 4),
                   c(5, 6, 7, 8),
                   c(9,10,11,12),
                   c(0,13,13, 0))
layout(layout_mat, heights = c(1,1,1,0.28))
par(mar = c(2.2, 4.5, 0.6, 1.5), mgp = c(2.4, 0.9, 0), family = "Arial")

for (i_num in seq_len(min(12, length(sitename_vec)))) {

    sitename = as.character(sitename_vec[i_num])
    siteid   = as.character(siteid_vec[i_num])
    site_dir = file.path(spatial_var_dir, sitename)

    r_dsmadi_path = file.path(site_dir, "dSMADI_climatology_median.tif")
    r_esi_path    = file.path(site_dir, "ESI_climatology_median.tif")

    v1 = read_vals_safe(r_dsmadi_path)
    v2 = read_vals_safe(r_esi_path)

    v1 = v1[is.finite(v1)]
    v2 = v2[is.finite(v2)]

    ## Match your example’s visual style (set a sensible xlim; adjust if your ranges differ)
    plot_two_hists(v1, v2,
                   xlab = "",
                   xlim = range(c(v1, v2), na.rm = TRUE),
                   breaks = 30,
                   col1 = COL_CLIM[1],
                   col2 = COL_CLIM[2],
                   cex_axis = 1.6)

    ## Panel tag like "(a) Yanco"
    tag_cex = if (i_num %in% c(3, 11)) 1.4 else 1.6
    legend("topleft",
           legend = paste0("(", letters[i_num], ") ", siteid),
           bty = "n", cex = tag_cex)
}

## Legend row
par(mar = c(1, 1, 0, 1))
plot(1, type = "n", axes = FALSE, xlab = "", ylab = "",
     xlim = c(0, 1), ylim = c(0, 1))
legend("center",
       legend = c("dSMADI (median climatology)", "ESI (median climatology)"),
       fill   = COL_CLIM,
       border = "black",
       bty    = "n",
       cex    = 1.6,
       horiz  = TRUE)
dev.off()

## -------------------------------------------------
## FIGURE 2: SD violin plots per site (grouped by metric)
## -------------------------------------------------

sd_list = lapply(seq_along(sitename_vec), function(i) {
    sitename = sitename_vec[i]
    site_dir = file.path(spatial_var_dir, sitename)

    d_sd_file = list.files(site_dir, pattern = "^dSMADI_clim_SD_.*\\.tif$", full.names = TRUE)
    e_sd_file = list.files(site_dir, pattern = "^ESI_clim_SD_.*\\.tif$",    full.names = TRUE)

    d_vals = if (length(d_sd_file)) read_vals_safe(d_sd_file[1]) else numeric(0)
    e_vals = if (length(e_sd_file)) read_vals_safe(e_sd_file[1]) else numeric(0)

    list(site = sitename, siteid = as.character(siteid_vec[i]), dSMADI = d_vals, ESI = e_vals)
})

# Calculate global min/max across all sites for each metric to enable consistent rescaling
dsmadi_range = range_or_na(unlist(lapply(sd_list, `[[`, "dSMADI"), use.names = FALSE))
esi_range    = range_or_na(unlist(lapply(sd_list, `[[`, "ESI"),    use.names = FALSE))

sd_list = lapply(sd_list, function(site_dat) {
    site_dat$dSMADI_scaled = rescale_to_unit(site_dat$dSMADI, dsmadi_range)
    site_dat$ESI_scaled    = rescale_to_unit(site_dat$ESI, esi_range)
    site_dat
})

png(png_violin, width = 1800, height = 1400)
layout(matrix(1:12, nrow = 3, byrow = TRUE))
par(mar = c(5, 5.5, 0.5, 2))  # Standard margins for data plots
par(family = "Arial")

# Make both point selection and horizontal jitter reproducible.
set.seed(JITTER_SEED)

for (i in seq_along(sd_list)) {

    par(mgp = c(2, 2.5, 0))

    site_dat = sd_list[[i]]

    if (length(site_dat$dSMADI_scaled) == 0 && length(site_dat$ESI_scaled) == 0) {
        plot.new()
        text(0.5, 0.5, paste(site_dat$site, "\nNo data"))
        next
    }

    ylim_use = c(0, 1)

    dsmadi_at     <- 1
    esi_at        <- 2
    dsmadi_box_at <- dsmadi_at + BOX_OFFSET
    esi_box_at    <- esi_at - BOX_OFFSET

    plot(NA,
         type = "n",
         xlim = c(0.5, 2.5),
         ylim = ylim_use,
         axes = FALSE,
         frame.plot = FALSE,
         xlab = "",
         ylab = "")

    if (length(site_dat$dSMADI_scaled)) {
        vioplot(site_dat$dSMADI_scaled,
                at = dsmadi_at,
                side = "left",
                add = TRUE,
                axes = FALSE,
                frame.plot = FALSE,
                drawRect = FALSE,
                col = COL_SD[1],
                border = COL_VIOLIN_BORDER,
                lwd = 3,
                wex = VIOLIN_WIDTH)
    }

    if (length(site_dat$ESI_scaled)) {
        vioplot(site_dat$ESI_scaled,
                at = esi_at,
                side = "right",
                add = TRUE,
                axes = FALSE,
                frame.plot = FALSE,
                drawRect = FALSE,
                col = COL_SD[2],
                border = COL_VIOLIN_BORDER,
                lwd = 3,
                wex = VIOLIN_WIDTH)
    }

    dsmadi_jitter <- sample_for_jitter(site_dat$dSMADI_scaled)
    esi_jitter    <- sample_for_jitter(site_dat$ESI_scaled)
    jitter_border <- COL_VIOLIN_BORDER

    if (length(dsmadi_jitter)) {
        points(jitter(rep(dsmadi_box_at, length(dsmadi_jitter)), amount = JITTER_AMOUNT),
               dsmadi_jitter,
               pch = 21,
               bg = set_color_alpha(COL_SD[1], JITTER_ALPHA),
               col = jitter_border,
               cex = JITTER_CEX,
               lwd = JITTER_LWD)
    }
    if (length(esi_jitter)) {
        points(jitter(rep(esi_box_at, length(esi_jitter)), amount = JITTER_AMOUNT),
               esi_jitter,
               pch = 21,
               bg = set_color_alpha(COL_SD[2], JITTER_ALPHA),
               col = jitter_border,
               cex = JITTER_CEX,
               lwd = JITTER_LWD)
    }

    # Draw summary statistics last so the bold dashed lines remain above points.
    draw_dashed_boxplot(site_dat$dSMADI_scaled, dsmadi_box_at)
    draw_dashed_boxplot(site_dat$ESI_scaled, esi_box_at)

    axis(1, at = c(dsmadi_at, esi_at), labels = c("dSMADI", "ESI"), cex.axis = 4)
    axis(2, at = c(0, 0.95), labels = c("Low", "High"), las = 3, cex.axis = 3.5)
    legend("topleft", legend = paste0("(", letters[i], ") ", site_dat$siteid), cex = 4, bty = "n")

    box(lwd = 1)
}

dev.off()
message("Saved SD violin plot figure: ", png_violin)
