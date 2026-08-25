#!/usr/bin/env Rscript
# Script: fig_a1_lon_transition.R
# Objective: Reproduce the Australian dSMADI paper figure associated with fig_a1_lon_transition.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External processed dSMADI products documented in the script body.
# Outputs: Publication figure files at paths documented in the script body.
# Usage: Rscript 3_figure_scripts/au/fig_a1_lon_transition.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   generate Himawari LST at 10 am solar time for Oz
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-02-20
# no runable code here, just for reference
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)
library(stringr)
library(parallel)
library(streamMetabolizer)
library(lubridate)
library(fields)

path2h8_lst      = '/datasets/work/d61-af-soilmoisture/work/SatelliteLST/ANU_calib_bom_cma/'
path2h8_lst_10am = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_himawari_lst_10am_local/'

DOI = seq(as.POSIXct('2016-01-01', tz='UTC'), as.POSIXct('2023-12-31', tz='UTC'), by='day')

# WA and SA/NT has different time zone
# we should consider the convertion from local solar time to UTC
# streamMetabolizer::convert_solartime_to_UTC

# Australian continent's longitude raster
aus_time_mtx = matrix(NA, nrow=1750, ncol=2100)

for (ll in 1:ncol(aus_time_mtx)) {

    aus_lon      = 112.01 + 0.02 * (ll-1)
    aus_utc_time = convert_solartime_to_UTC(as.POSIXct('2016-01-01 10:00:00', tz='UTC'), 
                                            longitude=aus_lon, time.type='mean solar')
    print(aus_utc_time)

    aus_utc_seconds  = seconds(aus_utc_time)
    aus_utc_baseline = seconds(as.POSIXct('2016-01-01 00:00:00', tz='UTC'))

    aus_time_mtx[,ll] = aus_utc_seconds - aus_utc_baseline
}

aus_utc_rst = rast(aus_time_mtx, extent=ext(112,154,-45,-10), crs=PROJ_LATLON)

k = 37

# himawari lst data
lst_utc_rst    = rast(paste0(path2h8_lst, format(DOI[k], '%Y/%m/%d/%Y%m%dT%H00-%H50_AHI_ANU_LSTv1.4.1_AusSubset_CloudMasked.nc')))[[1]]
lst_10am_local = rast(paste0('/datasets/work/d61-af-soilmoisture/work/agri_drought/1_himawari_lst_10am_local/', format(DOI[k], '%Y%m%d_AHI_ANU_LSTv1.4.1_10am_local_mosaiced.tif')))

lst_utc_rst[lst_utc_rst < 270] = 270; lst_utc_rst[lst_utc_rst > 330] = 330
lst_10am_local[lst_10am_local < 270] = 270; lst_10am_local[lst_10am_local > 330] = 330

png(paste0('/datasets/work/d61-af-soilmoisture/work/agri_drought/figures/h8_lon_transition.png'), width=1200, height=380)

m = cbind(1,2,3)
layout(m); par(mar = c(0.2,0.2,0.2,0.2)) # (1=bottom, 2=left, 3=top, 4=right)

image(raster(lst_utc_rst), col=TemperatureRamp(64), zlim = c(270,330), xlab = NA, ylab = NA, xaxt='n', yaxt='n')
addCoastLines(PROJ_LATLON, Colour='black')
abline(v = 150.41, col='red', lty = 'dashed', lwd = 2)    # this is the longitude with exactly 00:00 UTC = 10:00 local solar time
legend('topleft', legend=paste0('(', letters[1], ')'), bty='n', cex=2)

image(raster(aus_utc_rst), col=rev(viridis(64)), zlim = c(-1200,9600), xlab = NA, ylab = NA, xaxt='n', yaxt='n')
addCoastLines(PROJ_LATLON, Colour='black')
abline(v = 150.41, col='red', lty = 'dashed', lwd = 2)
legend('topleft', legend=paste0('(', letters[2], ')'), bty='n', cex=2)

image(raster(lst_10am_local), col=TemperatureRamp(64), zlim = c(270,330), xlab = NA, ylab = NA, xaxt='n', yaxt='n')
addCoastLines(PROJ_LATLON, Colour='black')
abline(v = 150.41, col='red', lty = 'dashed', lwd = 2)
legend('topleft', legend=paste0('(', letters[3], ')'), bty='n', cex=2)

dev.off()

## legend

png(paste0('/datasets/work/d61-af-soilmoisture/work/agri_drought/figures/legend.png'), width=1200, height=400)

m = cbind(1,2)
layout(m); par(mar = c(0.2,0.2,0.2,0.2)) # (1=bottom, 2=left, 3=top, 4=right)

plot.new(); par(cex = 2)
image.plot(legend.only = TRUE,                 # This tells R to draw only the legend
           zlim         = c(270,330),          # Set the range of values
           col          = TemperatureRamp(64), # Choose your color palette
           horizontal   = TRUE,                # Make the legend horizontal
           legend.mar   = 4,                   # Adjust space between plot and legend
           legend.width = 1)                   # Control legend bar thickness

plot.new(); par(cex = 2)
image.plot(legend.only = TRUE,                 # This tells R to draw only the legend
           zlim         = c(-1200,9600),       # Set the range of values
           col          = rev(viridis(64)),    # Choose your color palette
           horizontal   = TRUE,                # Make the legend horizontal
           legend.mar   = 4,                   # Adjust space between plot and legend
           legend.width = 1)                   # Control legend bar thickness

dev.off()
