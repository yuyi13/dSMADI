#!/usr/bin/env Rscript
# Script: 7_cor_aus.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 7_cor_aus.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/7_cor_aus.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   calculate correlation between API and SMADI
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-08-18
# no runable code here, just for reference
##################################################################

# load essential libraries
source('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/functions/function_SetupForGraphics.R')
library(terra)
library(lubridate)
library(foreach)
library(doParallel)

path2spei    = '/datasets/work/d61-af-soilmoisture/work/EO_collections/CEDA/CHIRPS_GLEAM_amended/'
path2rsmci   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rsmci/monthly/'
path2smadi   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/monthly_logScaling/'

out_path     = '/datasets/work/d61-af-soilmoisture/work/agri_drought/5_spatial_stats/spei_cor_aus_logScaling/'

if (!dir.exists(out_path)) dir.create(out_path, recursive=TRUE)

aus_5km      = rast(ext(112, 154, -45, -10), res=0.05, crs='EPSG:4326')

DOI_month    = seq(as.Date('2016-01-01'), as.Date('2022-12-01'), by='month')
DOI_day      = seq(as.Date('2016-01-01'), as.Date('2022-12-31'), by='day')

spei_stk_1m  = rast(paste0(path2spei, 'spei01.nc'))
spei_stk_3m  = rast(paste0(path2spei, 'spei03.nc'))
spei_stk_6m  = rast(paste0(path2spei, 'spei06.nc'))
spei_stk_12m = rast(paste0(path2spei, 'spei12.nc'))
spei_stk_24m = rast(paste0(path2spei, 'spei24.nc'))

rsmci_stk    = rast(paste0(path2rsmci, format(DOI_month, '%Y%m01_rSMCI_SMAP_monthly_5km.nc')))
rsmci_stk    = project(rsmci_stk, aus_5km, method='near')

smadi_stk    = rast(paste0(path2smadi, format(DOI_month, '%Y%m01_SMADI_SMAP+Himawari+MODIS_monthly_5km_logScaling.nc')))

# define a function to calculate temporal correlation for two time series
# this function is to be used with 'app' function in terra package

ts_cor = function(ts, cor.method) {

    # ts is a combination of two time series; first half = ts1; second half = ts2
    ts1 = ts[1:floor(length(ts)/2)]
    ts2 = ts[(floor(length(ts)/2)+1):length(ts)]

    # calculate correlation
    cor_val = cor(ts1, ts2, use='pairwise.complete.obs', method=cor.method)

    return(cor_val)
}

calculate_r2 <- function(ts) {

    # ts is a combination of two time series; first half = actual; second half = predicted
    actual    = ts[1:floor(length(ts)/2)]
    predicted = ts[(floor(length(ts)/2)+1):length(ts)]

    # Calculate total sum of squares
    tss <- sum((actual - mean(actual))^2, na.rm=TRUE)
    
    # Calculate residual sum of squares
    rss <- sum((actual - predicted)^2, na.rm=TRUE)
    
    # Calculate R-squared
    r2 <- 1 - (rss/tss)
    
    return(r2)
}

# calculate correlation between SPEI and SMCI/SMADI
for (m in c(1, 3, 6, 12, 24)){

    print(paste0('Calculating correlation for ', m, '-month time scale...'))

    spei_stk  = get(paste0('spei_stk_', m, 'm'))
    toi_idx   = which(time(spei_stk) %in% DOI_day)

    spei_toi  = spei_stk[[toi_idx]]
    spei_aus  = crop(spei_toi, ext(112, 154, -45, -10))

    rsmci_cor = app(c(spei_aus, rsmci_stk), fun=ts_cor, cor.method='pearson')
    smadi_cor = app(c(spei_aus, smadi_stk), fun=ts_cor, cor.method='pearson')

    rsmci_cor_abs = abs(rsmci_cor)
    smadi_cor_abs = abs(smadi_cor)

    cor_diff  = smadi_cor_abs - rsmci_cor_abs

    writeRaster(rsmci_cor_abs, paste0(out_path, 'rsmci_spei_cor_abs_', m, 'm.tif'), overwrite=TRUE)
    writeRaster(smadi_cor_abs, paste0(out_path, 'smadi_spei_cor_abs_', m, 'm.tif'), overwrite=TRUE)
    writeRaster(cor_diff, paste0(out_path, 'cor_abs_diff_', m, 'm.tif'), overwrite=TRUE)
}

# plot the correlation maps
library(raster)
library(pals)
library(viridis)

wheatbelt_shp = vect('/datasets/work/d61-af-soilmoisture/work/AUS_boundaries/grainbelt_bound/joined_belt.shp')

png('/datasets/work/d61-af-soilmoisture/work/agri_drought/figures/smadi_logScaling_spei_cor.png', width=2166, height=1200)

m = cbind(c(1, 2, 3), c(4, 5, 6), c(7, 8, 9), c(10, 11, 12), c(13, 14, 15))

layout(m); par(mar = c(0.2,0.2,0.2,0.2)) # (1=bottom, 2=left, 3=top, 4=right).

for (i in 1:5){

    m = c(1, 3, 6, 12, 24)[i]

    smadi_cor = rast(paste0(out_path, 'smadi_spei_cor_abs_', m, 'm.tif'))
    rsmci_cor = rast(paste0(out_path, 'rsmci_spei_cor_abs_', m, 'm.tif'))
    cor_diff  = rast(paste0(out_path, 'cor_abs_diff_', m, 'm.tif'))

    smadi_cor_median = round(median(smadi_cor[], na.rm=TRUE), 2)
    rsmci_cor_median = round(median(rsmci_cor[], na.rm=TRUE), 2)
    cor_diff_median  = round(median(cor_diff[], na.rm=TRUE), 2)

    smadi_cor_agri = crop(smadi_cor, wheatbelt_shp)
    rsmci_cor_agri = crop(rsmci_cor, wheatbelt_shp)
    cor_diff_agri  = crop(cor_diff, wheatbelt_shp)

    smadi_cor_agri_median = round(median(smadi_cor_agri[], na.rm=TRUE), 2)
    rsmci_cor_agri_median = round(median(rsmci_cor_agri[], na.rm=TRUE), 2)
    cor_diff_agri_median  = round(median(cor_diff_agri[], na.rm=TRUE), 2)

    image(raster(smadi_cor), col=viridis(64), zlim=c(0,1), xlab = NA, ylab = NA, xaxt='n', yaxt='n'); addCoastLines(Proj=PROJ_LATLON, Colour='black')
    plot(wheatbelt_shp, add=TRUE, border='red', lwd=3)
    legend('bottomleft', legend=c(paste0('(', letters[i+5], ') Cont. ,median = ', smadi_cor_median),
                                paste0('Agri. median = ', smadi_cor_agri_median)), bty='n', cex=3)

    image(raster(rsmci_cor), col=viridis(64), zlim=c(0,1), xlab = NA, ylab = NA, xaxt='n', yaxt='n'); addCoastLines(Proj=PROJ_LATLON, Colour='black')
    plot(wheatbelt_shp, add=TRUE, border='red', lwd=3)
    legend('bottomleft', legend=c(paste0('(', letters[i], ') Cont. median = ', rsmci_cor_median),
                                paste0('Agri. median = ', rsmci_cor_agri_median)), bty='n', cex=3)
    
    image(raster(cor_diff), col=coolwarm(64), zlim=c(-1,1), xlab = NA, ylab = NA, xaxt='n', yaxt='n'); addCoastLines(Proj=PROJ_LATLON, Colour='black')
    plot(wheatbelt_shp, add=TRUE, border='red', lwd=3)
    legend('bottomleft', legend=c(paste0('(', letters[i+10], ') Cont. median = ', cor_diff_median),
                                paste0('Agri. median = ', cor_diff_agri_median)), bty='n', cex=3)
}

dev.off()

png('/datasets/work/d61-af-soilmoisture/work/agri_drought/figures/legend.png', width=800, height=600)
fields::image.plot(smci_cor, col=coolwarm(64), zlim=c(-1,1))
dev.off()
