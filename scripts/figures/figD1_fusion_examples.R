#!/usr/bin/env Rscript
# Script: fig_8_spatial_examples.R
# Objective: Reproduce the Australian dSMADI paper figure associated with fig_8_spatial_examples.R.
# Author: Yi Yu
# Created: 2026-03-18
# Last updated: 2026-08-25
# Inputs: External processed dSMADI products documented in the script body.
# Outputs: Publication figure files at paths documented in the script body.
# Usage: Rscript 3_figure_scripts/au/fig_8_spatial_examples.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   Figures for the analysis
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-02-20
# no runable code here, just for reference
##################################################################

##################################################################
# Fig. Spatial examples for downscaled LST and NDVI
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(pals)
library(fields)

site_df = read.csv('/g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv')

path2h8_lst   = '/g/data/ym05/agri_drought/2_himawari_lst_masked/'
path2lan_lst  = '/g/data/yx97/users_unikey/yiyu0116/agri_drought_gadi/1_landsat_lst_masked/'
path2down_lst = '/g/data/ym05/agri_drought/3_downscaled_lst/'

path2mod_vi   = '/g/data/ym05/agri_drought/2_modis_ndvi_nbar/'
path2lan_vi   = '/g/data/yx97/users_unikey/yiyu0116/agri_drought_gadi/1_landsat_ndvi_masked/'
path2down_vi  = '/g/data/ym05/agri_drought/3_downscaled_ndvi/'
path2ub_vi    = '/g/data/ym05/agri_drought/3_downscaled_ndvi_ubestarfm/'

DOI1 = as.Date('2018-11-16')
DOI2 = as.Date('2019-12-14')

lst_max = 328
lst_min = 288
vi_max  = 0.6
vi_min  = 0.1

fig_letters = c(letters, paste0('a', letters))

#Whroo_ext = extent(144.6, 144.7, -36.5, -36.4) # Whroo cropland subset
Yanco_ext = extent(146.15, 146.25, -34.75, -34.65) # Yanco cropland subset

png('/g/data/ym05/agri_drought/figures/spatial_examples.png', width = 3200, height = 1600)
m = matrix(1:32, ncol=8, nrow=4, byrow=TRUE)

layout(m); par(family = "Arial", mar = c(0.5,0.5,0.5,0.5))

for (i in c(10, 12)){

    sitename = site_df$sitename[i]
    aoi_ext  = extent(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i])
    #zoom_ext = extent(round(site_df$lon[i] + c(-0.05, 0.05), 2), round(site_df$lat[i] + c(-0.05, 0.05), 2))

    if (i == 10){

        DOI = DOI1; n = 1
        zoom_ext = extent(round(site_df$lon[i] + c(-0.05, 0.05), 2), round(site_df$lat[i] + c(-0.05, 0.05), 2))

    } else if (i == 12){

        DOI = DOI2; n = 2
        zoom_ext = get(paste0(sitename, '_ext'))
    }

    h8_lst   = raster(list.files(paste0(path2h8_lst, sitename), pattern=format(DOI, '%Y%m%d'), full.names = TRUE))
    lan_lst  = raster(list.files(paste0(path2lan_lst, sitename), pattern=format(DOI, '%Y%m%d'), full.names = TRUE))
    down_lst = raster(list.files(paste0(path2lan_lst, sitename), pattern=format(DOI, '%Y%m%d'), full.names = TRUE))
    ub_lst   = raster(list.files(paste0(path2down_lst, sitename), pattern=format(DOI, '%Y%m%d'), full.names = TRUE))

    mod_vi   = raster(list.files(paste0(path2mod_vi, sitename), pattern=format(DOI, '%Y%m%d'), full.names = TRUE))
    lan_vi   = raster(list.files(paste0(path2lan_vi, sitename), pattern=format(DOI, '%Y%m%d'), full.names = TRUE))
    down_vi  = raster(list.files(paste0(path2down_vi, sitename), pattern=format(DOI, '%Y%m%d'), full.names = TRUE))
    ub_vi    = raster(list.files(paste0(path2ub_vi, sitename), pattern=format(DOI, '%Y%m%d'), full.names = TRUE))

    for (j in 1:2){
        for (k in 1:8){

            if (k <= 4){
                val_min = lst_min; val_max = lst_max
                select_col = TemperatureRamp(64)
            } else {
                val_min = vi_min; val_max = vi_max
                select_col = rev(ocean.haline(64))
            }

            obj_rst = get(paste0(c('h8_lst', 'lan_lst', 'down_lst', 'ub_lst', 'mod_vi', 'lan_vi', 'down_vi', 'ub_vi')[k]))
            obj_rst[obj_rst < val_min] = val_min; obj_rst[obj_rst > val_max] = val_max

            if (j == 1){

                image(obj_rst, col=select_col, zlim=c(val_min, val_max), xaxt='n', yaxt='n', xlab = NA, ylab = NA, cex.axis=1.5, cex.lab = 1.5)
                rect(zoom_ext[1],zoom_ext[3],zoom_ext[2],zoom_ext[4], lwd = 6)
                legend('topleft', paste0('(', fig_letters[k+16*(n-1)], ')'), bty='n', cex=6)
                lines(c(site_df$xmn[i], zoom_ext[1]), c(site_df$ymn[i], zoom_ext[3]), lty=2, lwd=6)
                lines(c(site_df$xmx[i], zoom_ext[2]), c(site_df$ymn[i], zoom_ext[3]), lty=2, lwd=6)

            } else {

                zoom_rst = crop(obj_rst, zoom_ext)
                image(zoom_rst, col=select_col, zlim=c(val_min, val_max), xaxt='n', yaxt='n', xlab = NA, ylab = NA, cex.axis=1.5, cex.lab = 1.5)
                legend('topleft', paste0('(', fig_letters[k+8+16*(n-1)], ')'), bty='n', cex=6)
            }
        }
    }
}

dev.off()

## legend

png(paste0('/g/data/ym05/agri_drought/figures/legend.png'), width=1200, height=400)

m = cbind(1,2)
layout(m)

plot.new()
image.plot(legend.only = TRUE,                 # This tells R to draw only the legend
           zlim         = c(lst_min, lst_max), # Set the range of values
           col          = TemperatureRamp(64), # Choose your color palette
           horizontal   = TRUE,                # Make the legend horizontal
           legend.mar   = 4,                   # Adjust space between plot and legend
           legend.width = 1,                   # Control legend bar thickness
           axis.args = list(                   # This is where we can customize the axis labels
                family = "Arial",
                mgp = c(3, 2, 0),              # smaller 2nd value -> numbers closer to the scale
                cex.axis = 2.5)                # larger axis-number font
)

plot.new()
image.plot(legend.only = TRUE,                 # This tells R to draw only the legend
           zlim         = c(vi_min, vi_max),   # Set the range of values
           col          = vegeRamp(64),        # Choose your color palette
           horizontal   = TRUE,                # Make the legend horizontal
           legend.mar   = 4,                   # Adjust space between plot and legend
           legend.width = 1,                   # Control legend bar thickness
           axis.args = list(                   # This is where we can customize the axis labels
                family = "Arial",
                mgp = c(3, 2, 0),              # smaller 2nd value -> numbers closer to the scale
                cex.axis = 2.5)                # larger axis-number font
)
dev.off()
