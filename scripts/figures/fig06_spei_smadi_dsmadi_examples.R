#!/usr/bin/env Rscript
# Script: fig_9_multi_ci.R
# Objective: Reproduce the Australian dSMADI paper figure associated with fig_9_multi_ci.R.
# Author: Yi Yu
# Created: 2026-03-26
# Last updated: 2026-08-25
# Inputs: External processed dSMADI products documented in the script body.
# Outputs: Publication figure files at paths documented in the script body.
# Usage: Rscript 3_figure_scripts/au/fig_9_multi_ci.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   Figures for the analysis
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-11-14
# no runable code here, just for reference
##################################################################

##################################################################
# Fig. dSMCI for the entire Australia
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)
library(pals)

path2rsmci_monthly = '/g/data/ym05/agri_drought/1_multi_ci_aus/rsmci/monthly'

# entire australia for the period of 2016-2023
rsmci_fl  = list.files(path2rsmci_monthly, full.names=TRUE)

png('/g/data/ym05/agri_drought/figures/aus_rsmci.png', width=5200, height=3200)

m = rbind(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12),
          c(13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24),
          c(25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36),
          c(37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48),
          c(49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60),
          c(61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72),
          c(73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, 84),
          c(85, 86, 87, 88, 89, 90, 91, 92, 93, 94, 95, 96))

layout(m); par(mar = c(0.2,0.2,0.2,0.2)) # (1=bottom, 2=left, 3=top, 4=right).

for (k in 1:length(rsmci_fl)){

    # convert to raster object for plotting (I think it has a better display lol)
    rst_doi = raster(rsmci_fl[k])

    image(rst_doi, col=rev(spectralRamp(64)), zlim=c(0,1),
          xlab = NA, ylab = NA, xaxt='n', yaxt='n')
    addCoastLines(Proj=PROJ_LATLON, Colour='black')
}

dev.off()

##################################################################
# Fig. SMADI (log scaling) for the entire Australia
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)
library(pals)

path2smadi_monthly = '/g/data/ym05/agri_drought/1_smadi_aus_10amlocal_5km/monthly_logScaling'

# entire australia for the period of 2016-2023
smadi_fl  = list.files(path2smadi_monthly, full.names=TRUE)

png('/g/data/ym05/agri_drought/figures/aus_smadi_10am_local_logScaling.png', width=5200, height=3200)

m = rbind(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12),
          c(13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24),
          c(25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36),
          c(37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48),
          c(49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60),
          c(61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72),
          c(73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, 84),
          c(85, 86, 87, 88, 89, 90, 91, 92, 93, 94, 95, 96))

layout(m); par(mar = c(0.2,0.2,0.2,0.2)) # (1=bottom, 2=left, 3=top, 4=right).

for (k in 1:length(smadi_fl)){

    # convert to raster object for plotting (I think it has a better display lol)
    rst_doi = raster(smadi_fl[k])

    image(rst_doi, col=rev(spectralRamp(64)), zlim=c(0,1),
          xlab = NA, ylab = NA, xaxt='n', yaxt='n')
    addCoastLines(Proj=PROJ_LATLON, Colour='black')
}

dev.off()

##################################################################
# Fig. SMADI (raw) for the entire Australia
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)
library(pals)

path2smadi_monthly = '/g/data/ym05/agri_drought/1_smadi_aus_10amlocal_5km/monthly'

# entire australia for the period of 2016-2023
smadi_fl  = list.files(path2smadi_monthly, full.names=TRUE)

png('/g/data/ym05/agri_drought/figures/aus_smadi_10am_local.png', width=5200, height=3200)

m = rbind(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12),
          c(13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24),
          c(25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36),
          c(37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48),
          c(49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60),
          c(61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72),
          c(73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, 84),
          c(85, 86, 87, 88, 89, 90, 91, 92, 93, 94, 95, 96))

layout(m); par(mar = c(0.2,0.2,0.2,0.2)) # (1=bottom, 2=left, 3=top, 4=right).

for (k in 1:length(smadi_fl)){

    # convert to raster object for plotting (I think it has a better display lol)
    rst_doi = raster(smadi_fl[k])
    rst_doi[rst_doi > 5] = 5

    image(rst_doi, col=rev(spectralRamp(64)), zlim=c(0,5),
          xlab = NA, ylab = NA, xaxt='n', yaxt='n')
    addCoastLines(Proj=PROJ_LATLON, Colour='black')
}

dev.off()

library(fields)

png('/g/data/ym05/agri_drought/figures/smadi_legend.png', width=800, height=600)
image.plot(rst_doi, col=rev(spectralRamp(64)), zlim=c(0,5))
dev.off()

##################################################################
# Fig. SMADI for selected OzFlux regions (with croplands)
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)
library(pals)

irri   = raster('/g/data/ym05/agri_drought/irrigation_area/USGS_GFSAD_croplands_30m.tiff')
spei12 = rast('/g/data/yx97/EO_collections/CEDA/CHIRPS_GLEAM_amended/spei12.nc')

path2smadi_aus_monthly   = '/g/data/ym05/agri_drought/1_smadi_aus_10amlocal_5km/monthly_logScaling/'
path2smadi_local_monthly = '/g/data/ym05/agri_drought/4_smadi_local_logScaling/S-GRAFS/monthly/ubestarfm/'

site_df = read.csv('/g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv')

Calperum_ext = extent(140.5, 140.6, -34.5, -34.4) # Calperum cropland subset
Ridgefield_ext = extent(116.95, 117.05, -32.5, -32.4) # Ridgefield cropland subset
Whroo_ext    = extent(144.6, 144.7, -36.5, -36.4) # Whroo cropland subset
#Yanco_ext    = extent(146.1, 146.2, -34.8, -34.7) # Yanco cropland subset
Yanco_ext    = extent(146.05, 146.15, -34.75, -34.65)

png(paste0('/g/data/ym05/agri_drought/figures/SMADI_local/cropland_smadi.png'), width=2700, height=1800)

m = rbind(c(1, 3, 5, 7, 9, 11, 13, 15, 17),
          c(2, 4, 6, 8, 10, 12, 14, 16, 18),
          c(19, 21, 23, 25, 27, 29, 31, 33, 35),
          c(20, 22, 24, 26, 28, 30, 32, 34, 36),
          c(37, 39, 41, 43, 45, 47, 49, 51, 53),
          c(38, 40, 42, 44, 46, 48, 50, 52, 54))

layout(m); par(mar = c(0.2,0.2,0.2,0.2)) # (1=bottom, 2=left, 3=top, 4=right)

# spei12

defined_period = seq(as.Date('2019-08-01'), as.Date('2019-10-01'), by='month')
spei_select = spei12[[which(time(spei12) %in% defined_period)]]

for (i in c(6, 10, 12)){

    sitename = site_df$sitename[i]

    # aoi sub extent
    local_ext = extent(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i])
    zoom_ext  = get(paste0(site_df$sitename[i], '_ext'))

    for (k in 1:3){

        rst = raster(spei_select[[k]])

        local_subset = crop(rst, local_ext)
        image(local_subset, zlim=c(-2,0), col=spectralRamp(64), xlab = NA, ylab = NA, xaxt='n', yaxt='n')
        rect(zoom_ext[1],zoom_ext[3],zoom_ext[2],zoom_ext[4], lwd = 6)
        lines(c(site_df$xmn[i], zoom_ext[1]), c(site_df$ymn[i], zoom_ext[3]), lty=2, lwd=6)
        lines(c(site_df$xmx[i], zoom_ext[2]), c(site_df$ymn[i], zoom_ext[3]), lty=2, lwd=6)

        zoom_subset  = crop(rst, zoom_ext)
        image(zoom_subset, zlim=c(-2,0), col=spectralRamp(64), xlab = NA, ylab = NA, xaxt='n', yaxt='n')
    }
}

# smadi and downscaled smadi

defined_pattern = '201909|201910|201911'
smadi_aus_fl = list.files(path2smadi_aus_monthly, pattern=defined_pattern, full.names=TRUE)

for (varname in c('aus', 'local')){

    for (i in c(6, 10, 12)){

        sitename = site_df$sitename[i]
        smadi_local_fl  = list.files(paste0(path2smadi_local_monthly, sitename), pattern=defined_pattern, full.names=TRUE)

        smadi_fl = get(paste0('smadi_', varname, '_fl'))

        # aoi sub extent
        local_ext = extent(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i])
        zoom_ext  = get(paste0(site_df$sitename[i], '_ext'))

        for (k in 1:3){

            rst = raster(smadi_fl[k])

            local_subset = crop(rst, local_ext)
            image(local_subset, zlim=c(0,1), col=rev(spectralRamp(64)), xlab = NA, ylab = NA, xaxt='n', yaxt='n')
            rect(zoom_ext[1],zoom_ext[3],zoom_ext[2],zoom_ext[4], lwd = 6)
            lines(c(site_df$xmn[i], zoom_ext[1]), c(site_df$ymn[i], zoom_ext[3]), lty=2, lwd=6)
            lines(c(site_df$xmx[i], zoom_ext[2]), c(site_df$ymn[i], zoom_ext[3]), lty=2, lwd=6)

            zoom_subset  = crop(rst, zoom_ext)
            image(zoom_subset, zlim=c(0,1), col=rev(spectralRamp(64)), xlab = NA, ylab = NA, xaxt='n', yaxt='n')
        }
    }
}

dev.off()

##################################################################
# Fig. SMADI for Yanco only (using satellite & upscaled data)
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)
library(pals)

path2smadi_aus     = '/g/data/ym05/agri_drought/1_smadi_aus_monthly_10am_local_5km/no_climatology'
path2smadi_smap_sm = '/scratch3/yu071/agri_drought/4_smadi_local_monthly_100m/ubestarfm/Yanco'
path2smadi_up_sm   = '/g/data/ym05/agri_drought/4_Yanco_validation/smadi/monthly'

#Yanco_ext = extent(146.1, 146.2, -34.8, -34.7) # Yanco cropland subset
Yanco_ext = extent(146.07, 146.11, -34.73, -34.7) # Yanco cropland subset

png('/g/data/ym05/agri_drought/figures/SMADI_local/Yanco_smap_smadi_100m.png', width=4800, height=2400)

smadi_fl = list.files(path2smadi_smap_sm, full.names=TRUE)
#smadi_fl = list.files(path2smadi_aus, full.names=TRUE)

m = rbind(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12),
          c(13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24),
          c(25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36),
          c(37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48),
          c(49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60),
          c(61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72))

layout(m); par(mar = c(0.2,0.2,0.2,0.2)) # (1=bottom, 2=left, 3=top, 4=right).

for (k in 1:72){

    # convert to raster object for plotting (I think it has a better display lol)
    rst_doi = raster(smadi_fl[k])
    subset  = crop(rst_doi, Yanco_ext)

    image(subset, col=rev(spectralRamp(64)), zlim=c(0,5),
          xlab = NA, ylab = NA, xaxt='n', yaxt='n')
}

dev.off()

##################################################################

png('/g/data/ym05/agri_drought/figures/SMADI_local/Yanco_upscaled_smadi.png', width=4800, height=2400)

smadi_fl  = list.files(path2smadi_up_sm, full.names=TRUE)

m = rbind(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12),
          c(13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24),
          c(25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36),
          c(37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48),
          c(49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60),
          c(61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72))

layout(m); par(mar = c(0.2,0.2,0.2,0.2)) # (1=bottom, 2=left, 3=top, 4=right).

for (k in 1:72){

    # convert to raster object for plotting (I think it has a better display lol)
    rst_doi = raster(smadi_fl[k])
    subset  = crop(rst_doi, Yanco_ext)

    image(subset, col=rev(spectralRamp(64)), zlim=c(0,5),
          xlab = NA, ylab = NA, xaxt='n', yaxt='n')
}

dev.off()

#####################
# land cover map
#####################

library(raster)
library(terra)

Yanco_ext = extent(146.07, 146.11, -34.74, -34.7) # Yanco cropland subset

lc = rast('/g/data/yx97/EO_collections/ESA/WorldCover/ESA_WorldCover_10m_v200.tif')
lc_subset = crop(lc, Yanco_ext)

png('/g/data/ym05/agri_drought/figures/SMADI_local/CIA_lc.png', width=580, height=600)

par(mar = c(0.2,0.2,0.2,0.2))

# esa colour scheme
colours <- c('#006400', '#ffbb22', '#ffff4c', '#f096ff', '#fa0000', 
            '#b4b4b4', '#f0f0f0', '#0064c8', '#0096a0', '#00cf75', '#fae6a0')
colours_alpha <- adjustcolor(colours, alpha.f = 0.8)  # 0=fully transparent, 1=opaque
# lc values = c(10, 20, 30, 40, 50, 60, 70, 80, 90, 95, 100)
lc_breaks = c(0, 11, 21, 31, 41, 51, 61, 71, 81, 91, 96, 101)

image(raster(lc_subset), col=colours_alpha, breaks = lc_breaks, xlab = NA, ylab = NA, cex.axis=2)

dev.off()

#####################
# yanco satellite map
#####################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)

yanco_aoi = rast(ext(146.07, 146.11, -34.74, -34.7), res=0.00025, crs=PROJ_LATLON)

# data paths
l8_path = '/g/data/ym05/model_averaging/landsat_satellite_img/' # 092/084 is the tile for yanco

l8_blue  = rast(paste0(l8_path, 'ga_ls8c_nbar_3-1-0_092084_2020-10-13_final_band02.tif'))
l8_green = rast(paste0(l8_path, 'ga_ls8c_nbar_3-1-0_092084_2020-10-13_final_band03.tif'))
l8_red   = rast(paste0(l8_path, 'ga_ls8c_nbar_3-1-0_092084_2020-10-13_final_band04.tif'))

l8_blue  = project(l8_blue, yanco_aoi, method='near')
l8_green = project(l8_green, yanco_aoi, method='near')
l8_red   = project(l8_red, yanco_aoi, method='near')

l8_stk   = c(l8_red, l8_green, l8_blue)

png('/g/data/ym05/agri_drought/figures/SMADI_local/CIA_rgb_20201013.png', width=580, height=600)

par(mar = c(0.2,0.2,0.2,0.2))

raster::plotRGB(stack(l8_stk), r=1, g=2, b=3, stretch='lin', alpha=230, scale=1, axes=FALSE, col=c('red', 'green', 'blue'))

dev.off()
