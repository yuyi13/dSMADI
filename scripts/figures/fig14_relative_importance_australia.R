#!/usr/bin/env Rscript
# Script: 9_fig_rel_imp_plotrgb_custom.R
# Objective: Render a relative-importance RGB map with terra::plotRGB using user-defined channel colors and safe preprocessing.
# Author: Yi Yu (yi.yu.phd@gmail.com)
# Created: 2026-03-05
# Last updated: 2026-08-25
# Inputs: 3-layer NetCDF relative-importance raster; optional boundary shapefiles; optional channel colors.
# Outputs: A PNG map with custom-mixed RGB channels.
# Usage: Rscript 9_fig_rel_imp_plotrgb_custom.R [input_nc] [output_png] [col_r] [col_g] [col_b] [aus_boundary_shp|none] [grainbelt_boundary_shp|none]
# Dependencies: R packages ncdf4, terra, ggsci

library(ncdf4)
library(terra)
library(ggsci)

default_input_nc <- "/g/data/ym05/agri_drought/5_spatial_stats/relative_imp_aus/rel_imp_taylor_aus_weekly_5km.nc"
default_output_png <- "/g/data/ym05/agri_drought/figures/rel_imp_taylor_aus_weekly_5km_plotrgb_custom.png"
default_aus_boundary <- "/g/data/yx97/aus_bounds/aus_adm/AUS_adm0.shp"
default_grainbelt_boundary <- "/g/data/yx97/aus_bounds/grainbelt_bound/joined_belt.shp"
scicol <- pal_nejm("default", alpha = 1)(8)
default_channel_cols <- c("firebrick1", scicol[7], scicol[2]) # R=rTCI, G=VCI_lag, B=rSMCI

print_usage <- function() {
  cat(
    "Usage:\n",
    "  Rscript 9_fig_rel_imp_plotrgb_custom.R [input_nc] [output_png] [col_r] [col_g] [col_b] [aus_boundary_shp|none] [grainbelt_boundary_shp|none]\n\n",
    "Arguments (all optional):\n",
    "  input_nc              Path to NetCDF with at least 3 layers (default: project file)\n",
    "  output_png            Output PNG path (default: project figure path)\n",
    "  col_r                 Color for rTCI channel contribution (default: firebrick1)\n",
    "  col_g                 Color for VCI_lag channel contribution (default: NEJM palette color)\n",
    "  col_b                 Color for rSMCI channel contribution (default: NEJM palette color)\n",
    "  aus_boundary_shp      Australia boundary shapefile path, or 'none' to skip\n",
    "  grainbelt_boundary_shp Grainbelt boundary shapefile path, or 'none' to skip\n"
  )
}

validate_color <- function(col_value, label) {
  tryCatch(
    {
      col2rgb(col_value)
      TRUE
    },
    error = function(e) {
      stop("Invalid color for ", label, ": ", col_value)
    }
  )
}

prepare_boundary <- function(shp_path, template_raster, label) {
  if (tolower(shp_path) == "none") {
    return(NULL)
  }

  if (!file.exists(shp_path)) {
    warning("Boundary not found for ", label, ": ", shp_path, ". Skipping overlay.")
    return(NULL)
  }

  shp <- suppressWarnings(vect(shp_path))
  template_crs <- crs(template_raster, proj = TRUE)
  if (nzchar(template_crs) && !same.crs(shp, template_crs)) {
    shp <- project(shp, template_crs)
  }
  shp
}

args <- commandArgs(trailingOnly = TRUE)
if (any(args %in% c("-h", "--help"))) {
  print_usage()
  quit(status = 0)
}

input_nc <- if (length(args) >= 1) args[1] else default_input_nc
output_png <- if (length(args) >= 2) args[2] else default_output_png
col_r <- if (length(args) >= 3) args[3] else default_channel_cols[1]
col_g <- if (length(args) >= 4) args[4] else default_channel_cols[2]
col_b <- if (length(args) >= 5) args[5] else default_channel_cols[3]
aus_boundary_path <- if (length(args) >= 6) args[6] else default_aus_boundary
grainbelt_boundary_path <- if (length(args) >= 7) args[7] else default_grainbelt_boundary

if (!grepl("\\.png$", output_png, ignore.case = TRUE)) {
  output_png <- paste0(output_png, ".png")
}

if (!file.exists(input_nc)) {
  stop("Input NetCDF not found: ", input_nc)
}

validate_color(col_r, "col_r (rTCI)")
validate_color(col_g, "col_g (VCI_lag)")
validate_color(col_b, "col_b (rSMCI)")

rel_imp_stk <- suppressWarnings(rast(input_nc))
if (nlyr(rel_imp_stk) < 3) {
  stop("Input raster must contain at least 3 layers.")
}

target_names <- c("rSMCI", "rTCI", "VCI_lag")
if (all(target_names %in% names(rel_imp_stk))) {
  rel_comp <- rel_imp_stk[[target_names]]
} else {
  rel_comp <- rel_imp_stk[[1:3]]
  names(rel_comp) <- target_names
}

# Clamp to [0,1] and replace non-finite values safely.
sanitize_fun <- function(x) {
  x[!is.finite(x)] <- 0
  pmin(1, pmax(0, x))
}
rel_comp <- app(rel_comp, fun = sanitize_fun)
names(rel_comp) <- target_names

channel_rst <- rel_comp[[c("rTCI", "VCI_lag", "rSMCI")]]
channel_cols <- c(col_r, col_g, col_b)
mix_mat <- t(col2rgb(channel_cols)) / 255

# Linear mixing to produce output RGB channels.
r_out <- channel_rst[[1]] * mix_mat[1, 1] + channel_rst[[2]] * mix_mat[2, 1] + channel_rst[[3]] * mix_mat[3, 1]
g_out <- channel_rst[[1]] * mix_mat[1, 2] + channel_rst[[2]] * mix_mat[2, 2] + channel_rst[[3]] * mix_mat[3, 2]
b_out <- channel_rst[[1]] * mix_mat[1, 3] + channel_rst[[2]] * mix_mat[2, 3] + channel_rst[[3]] * mix_mat[3, 3]

rgb_rst <- c(
  clamp(r_out, lower = 0, upper = 1, values = TRUE),
  clamp(g_out, lower = 0, upper = 1, values = TRUE),
  clamp(b_out, lower = 0, upper = 1, values = TRUE)
)
names(rgb_rst) <- c("R_out", "G_out", "B_out")
rgb_rst <- rgb_rst * 255

sum_comp <- rel_comp[[1]] + rel_comp[[2]] + rel_comp[[3]]
valid_mask <- sum_comp > 0
rgb_rst <- mask(rgb_rst, valid_mask, maskvalues = 0, updatevalue = NA)

aus_boundary <- prepare_boundary(aus_boundary_path, rel_imp_stk, "Australia")
grainbelt_boundary <- prepare_boundary(grainbelt_boundary_path, rel_imp_stk, "Grainbelt")

out_dir <- dirname(output_png)
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

png(filename = output_png, width = 800, height = 800)

plot_mar <- c(4, 4, 2, 2)
par(family = "Arial", mar = plot_mar, mgp = c(3, 1, 0), cex = 1.2)

plotRGB(
  rgb_rst,
  r = 1,
  g = 2,
  b = 3,
  scale = 255,
  mar = plot_mar,
  axes = FALSE,
  xlab = "",
  ylab = ""
)

axis(1, cex.axis = 2)
axis(2, cex.axis = 2, las = 1)
#mtext("Longitude", side = 1, line = 3, cex = 1.2)
#mtext("Latitude", side = 2, line = 3, cex = 1.2)
box()

if (!is.null(aus_boundary)) {
  plot(aus_boundary, add = TRUE, border = "black", lwd = 2)
}
if (!is.null(grainbelt_boundary)) {
  plot(grainbelt_boundary, add = TRUE, border = "red", lwd = 3)
}

comment = 
"
terra::sbar(
  d = 1000,
  xy = 'bottomleft',
  divs = 4,
  type = 'bar',
  below = 'km',
  lonlat = is.lonlat(rel_imp_stk),
  cex=2
)
"
dev.off()

message("Saved plotRGB map to: ", output_png)
