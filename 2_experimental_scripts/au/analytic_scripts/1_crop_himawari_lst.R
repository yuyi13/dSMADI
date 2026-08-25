#!/usr/bin/env Rscript
# Script: 1_crop_himawari_lst.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 1_crop_himawari_lst.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/1_crop_himawari_lst.R
# Dependencies: R packages and external tools documented in the script body.

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(stringr)
library(terra)
library(foreach)
library(doParallel)
library(datetimeutils)

site_df = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')

# parallel computing
cl = makeCluster(12)
registerDoParallel(cl)

DOI = seq(as.Date('2015-08-01'), as.Date('2024-02-29'), by='day')

path2h8_lst = '/datasets/work/d61-af-soilmoisture/work/SatelliteLST/ANU_calib_bom_cma/'
path2time   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/gadi_data/1_landsat_lst_masked_UTCtime/'
out_path    = '/datasets/work/d61-af-soilmoisture/work/agri_drought/2_himawari_lst_masked/'

foreach (i = 1:nrow(site_df), .packages=c('terra', 'datetimeutils', 'stringr', 'ncdf4')) %dopar% {

    # we need to consider the consistency of acquisition time of Landsat and Himawari data
    # roughly speaking, WA (02:00 UTC), SA (00:30 UTC) and East (00:00 UTC)
    # but we need to do better than this hourly interval; we want 10-min interval
    landsat_fl    = list.files(paste0(path2time, site_df$sitename[i]), pattern='LST_SW_cloudrm', full.names=TRUE)
    landsat_time  = as.POSIXct(str_sub(landsat_fl, -19, -5), format = '%Y%m%dT%H%M%S', tz='UTC')
    
    # match the landsat time to the closest 10-min interval
    landsat_10min = roundPOSIXt(landsat_time, '10 min')
    landsat_10min = format(landsat_10min, '%H%M')[1]

    # also need hourly interval to identify the filename
    landsat_hour    = roundPOSIXt(landsat_time, '1 hour')
    hima_hour_start = format(landsat_hour, '%H%M')[1]
    hima_hour_end   = paste0(substr(hima_hour_start, 1, 2), '50')

    print(list(site_df$sitename[i], landsat_10min))

    # study roi
    PROJ_LATLON = '+proj=longlat +datum=WGS84'
    roi = rast(ext(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i]), res=0.001, crs=PROJ_LATLON)

    # output
    output = paste0(out_path, site_df$sitename[i], '/')
    if (!dir.exists(output)) dir.create(output, recursive = TRUE)

    for (k in 1:length(DOI)) {
        
        # find the coincident Himawari LST data
        lst_file = paste0(path2h8_lst, format(DOI[k], '%Y/%m/%d/%Y%m%dT'), hima_hour_start, '-', hima_hour_end, 
                            '_AHI_ANU_LSTv1.4.1_AusSubset_CloudMasked.nc')
        
        if (file.exists(lst_file)) {

            lst_hourly = rast(lst_file)
            layer_idx  = which(format(time(lst_hourly), '%H%M') == landsat_10min)
            lst_chosen = lst_hourly[[layer_idx]]

            # crop to the study site
            lst_roi    = project(lst_chosen, roi, method='near')
            writeCDF(lst_roi, paste0(output, 'AHI_ANU_LSTv1.4.1_cloudrm_', format(DOI[k], '%Y%m%d'), 'T', landsat_10min, '.nc'),
                     varname = 'LST', overwrite=TRUE)
        } else {
            
            writeCDF(roi, paste0(output, 'AHI_ANU_LSTv1.4.1_cloudrm_', format(DOI[k], '%Y%m%d'), 'T', landsat_10min, '.nc'),
                     varname = 'LST', overwrite=TRUE)
        }
    }
}
