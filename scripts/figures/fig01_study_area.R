#!/usr/bin/env Rscript
# Script: fig_1_study_area.R
# Objective: Generate the Australia study-area and site land-cover figures for the agri_drought project.
# Author: Yi Yu (yi.yu.phd@gmail.com)
# Created: 2026-03-09
# Last updated: 2026-08-25
# Inputs: ESA WorldCover raster, Australia and wheatbelt shapefiles, and /g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv.
# Outputs: /g/data/ym05/agri_drought/figures/australia.png, /g/data/ym05/agri_drought/figures/sitefigure.png, and /g/data/ym05/agri_drought/figures/legend.png.
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au/fig_1_study_area.R
# Dependencies: R packages ncdf4, terra, fields, pals; function_SetupForGraphics.R.

library(ncdf4)
library(raster)
library(terra)
library(fields)
library(pals)

aus_bound     = vect('/g/data/yx97/aus_bounds/aus_adm/AUS_adm0.shp')
wheatbelt_shp = vect('/g/data/yx97/aus_bounds/grainbelt_bound/joined_belt.shp')

lc_1km = rast('/g/data/yx97/EO_collections/ESA/WorldCover/ESA_WorldCover_1km_v200.tif')
lc_1km = crop(lc_1km, aus_bound, mask=TRUE)
lc_1km[lc_1km == 80] = NA

site_df = read.csv('/g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv')

# esa colour scheme
colours <- c('#006400', '#ffbb22', '#ffff4c', '#f096ff', '#fa0000', 
            '#b4b4b4', '#f0f0f0', '#0064c8', '#0096a0', '#00cf75', '#fae6a0')
colours_alpha <- adjustcolor(colours, alpha.f = 0.8)  # 0=fully transparent, 1=opaque
#LandCoverRamp <- colorRampPalette(colours_alpha)

# lc values = c(10, 20, 30, 40, 50, 60, 70, 80, 90, 95, 100)
lc_breaks = c(0, 11, 21, 31, 41, 51, 61, 71, 81, 91, 96, 101)

png('/g/data/ym05/agri_drought/figures/australia.png', width=800, height=800)

# mgp[1]: distance of axis title (xlab, ylab) from plot
# mgp[2]: distance of axis tick labels (numbers like 112, 154) from axis line
# mgp[3]: position of the axis line/ticks (usually 0)
par(family = "Arial", mgp = c(3, 1.4, 0))

image(raster(lc_1km), col=colours_alpha, breaks = lc_breaks, xlab = NA, ylab = NA, cex.axis=2)

scalebar(1000, divs=4, type='bar', cex=2, below='km')

plot(aus_bound, add=TRUE, border='black', lwd=2)
plot(wheatbelt_shp, add=TRUE, border='red', lwd=3)

for (k in 1:12){
    rect(site_df$xmn[k], site_df$ymn[k], site_df$xmx[k], site_df$ymx[k], col=NA, border='black', lwd=5)
}

dev.off()

# site figure

lc_100m = rast('/g/data/yx97/EO_collections/ESA/WorldCover/ESA_WorldCover_100m_v200.tif')

png('/g/data/ym05/agri_drought/figures/sitefigure.png', width=1500, height=1200)

m = rbind(c(1, 2, 3, 4), c(5, 6, 7, 8), c(9, 10, 11, 12))
# mar (1=bottom, 2=left, 3=top, 4=right)
layout(m); par(family = "Arial", mar = c(2.5, 4, 4, 2), mgp = c(3, 1.6, 0))

for (k in 1:12){
    
    print(site_df$sitename[k])
    sub = crop(lc_100m, ext(site_df$xmn[k], site_df$xmx[k], site_df$ymn[k], site_df$ymx[k]))

    image(raster(sub), col=colours_alpha, breaks = lc_breaks, xlab = NA, ylab = NA, xaxs='i', yaxs='i', cex.axis=2.2)
    
    title(paste0('(', letters[k], ') ', site_df$siteid[k]), cex.main=3)
    points(site_df$lon[k], site_df$lat[k], pch=17, col='black', cex=6)
}

dev.off()

# plot legend

values <- c(10, 20, 30, 40, 50, 60, 80, 90, 95)
colours <- c('#006400', '#ffbb22', '#ffff4c', '#f096ff', '#fa0000', 
            '#b4b4b4', '#0064c8', '#0096a0', '#00cf75')
colours_alpha <- adjustcolor(colours, alpha.f = 0.8)  # 0=fully transparent, 1=opaque

descriptions <- c('Tree cover', 'Shrubland', 'Grassland', 'Cropland', 'Built-up',
                 'Sparse vegetation', 'Water bodies', 'Herbaceous wetland', 'Mangroves')

# Create a data frame for legend handling
legend_df <- data.frame(
    value = values,
    color = colours,
    description = descriptions
)

png('/g/data/ym05/agri_drought/figures/legend.png', width=1200, height=1000)

par(family = "Arial", cex=1.5)

plot(1:20, 1:20, col='white')

# Land cover legend
legend("center", 
       legend = c(descriptions, 'FLUXNET'),
       fill = c(colours_alpha, NA),    # Colors for land cover classes and sites
       col = c(rep(NA, length(descriptions)), 'black'),
       border = c(rep("black", length(descriptions)), NA), # border colour
       pch = c(rep(NA, length(descriptions)), 17),           # Point symbol only for OzNet sites
       pt.cex = 2.5,                       # Size of the point symbol
       bty = "n",
       cex = 2,
       ncol = 2)

dev.off()
