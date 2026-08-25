#!/usr/bin/env Rscript
# Script: 0_gen_lst_10am_local.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 0_gen_lst_10am_local.R.
# Author: Yi Yu
# Created: 2026-01-12
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/0_gen_lst_10am_local.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   generate Himawari LST at 10 am solar time for Oz
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-08-10
# no runable code here, just for reference
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)
library(stringr)
library(parallel)
library(streamMetabolizer)
library(lubridate)

path2h8_lst    = '/datasets/work/d61-af-soilmoisture/work/SatelliteLST/ANU_calib_bom_cma/'
out_path       = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_himawari_lst_10am_local/'

DOI = seq(as.POSIXct('2016-01-01', tz='UTC'), as.POSIXct('2023-12-31', tz='UTC'), by='day')

# WA and SA/NT has different time zone
# we should consider the convertion from local solar time to UTC
# streamMetabolizer::convert_solartime_to_UTC

# Australian continent's longitude raster
aus_time_mtx = matrix(NA, nrow=1750, ncol=2100)

for (ll in 1:ncol(aus_time_mtx)) {

    aus_lon      = 112.01 + 0.02 * (ll-1)
    aus_utc_time = convert_solartime_to_UTC(as.POSIXct('2016-01-01 10:00:00', tz='UTC'), # The 'UTC' here is a 'nominal' timezone, not the real UTC
                                            longitude=aus_lon, time.type='mean solar')
    print(aus_utc_time)

    aus_utc_seconds  = seconds(aus_utc_time)
    aus_utc_baseline = seconds(as.POSIXct('2016-01-01 00:00:00', tz='UTC'))

    aus_time_mtx[,ll] = aus_utc_seconds - aus_utc_baseline
}

aus_utc_rst = rast(aus_time_mtx, extent=ext(112,154,-45,-10), crs=PROJ_LATLON)

#image(aus_utc_rst)
#addCoastLines(PROJ_LATLON, col='black')
#abline(v = 150.41) # this is the longitude with exactly 00:00 UTC = 10:00 local solar time

aus_lon_row  = seq(112.01, 154, by=0.02)
aus_time_row = aus_time_mtx[1,]
time_seq     = seq(-1200, 9600, by=600)

for (k in 1:length(DOI)){

    print(paste0('Processing ', DOI[k]))

    lst_list = c()

    for (j in 1:(length(time_seq)-1)){

        #print(paste0('Processing ', DOI[k], ' ', time_seq[j], ' seconds'))

        # find our which part of the raster is in the time range
        time_range = c(time_seq[j], time_seq[j+1])
        time_stamp = DOI[k] + seconds(time_range)

        # find himawari lst file
        lst_file   = paste0(path2h8_lst, format(time_stamp[1], '%Y/%m/%d/%Y%m%dT%H00-%H50_AHI_ANU_LSTv1.4.1_AusSubset_CloudMasked.nc'))
        
        if (file.exists(lst_file)) {

            lst_stk    = rast(lst_file)
            lst_select = lst_stk[[which(time(lst_stk) == time_stamp[1])]]

            # find the corresponding longitude range of aus_utc_rst
            lon_idx    = which(aus_time_row >= time_range[1] & aus_time_row < time_range[2])
            lon_range  = c(aus_lon_row[lon_idx][1]-0.01, aus_lon_row[lon_idx][length(lon_idx)]+0.01)

            lst_subset = crop(lst_select, extent(lon_range[1], lon_range[2], -45, -10))
            lst_list   = c(lst_list, lst_subset)
        }
    }

    lst_list$fun='mean'
    lst_10am_local = do.call(mosaic, lst_list)

    writeRaster(lst_10am_local, paste0(out_path, format(DOI[k], '%Y%m%d'), '_AHI_ANU_LSTv1.4.1_10am_local_AusMosaic.tif'), overwrite=TRUE)
    file.remove(paste0(out_path, format(DOI[k], '%Y%m%d'), '_AHI_ANU_LSTv1.4.1_10am_local_AusMosaic.tif.aux.json'))
}
