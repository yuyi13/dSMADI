#!/usr/bin/env Rscript
# Script: 0_cond_cap_aus_monthly.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 0_cond_cap_aus_monthly.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/0_cond_cap_aus_monthly.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   monthly cond index for Australia 
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-07-03
# no runable code here, just for reference
##################################################################

library(terra)
library(stringr)
library(lubridate)
library(foreach)
library(doParallel)

cl = makeCluster(3)
registerDoParallel(cl)

path2h8_lst    = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_himawari_lst_10am_local/'
path2brdf_ndvi = '/datasets/work/d61-af-soilmoisture/work/MODIS_data/MCD43A4_BRDF/NDVI/'
path2smap      = '/datasets/work/d61-af-soilmoisture/work/SatelliteSM/SMAP/global_daily_0.1deg_v2/'
path2grafs     = '/datasets/work/d61-af-soilmoisture/work/agri_drought/S-GRAFS/SM_vol_1km/'

out_path       = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/aus/'

aus_temp = rast(ext(112, 154, -45, -10), res=0.02, crs='EPSG:4326')

# we want to remove the climatology effects, so we need to calculate the max and min for each month
foreach (m = 1:12, .packages=c('terra', 'stringr')) %dopar% {

    DOI = seq(as.Date('2016-01-01'), as.Date('2023-12-31'), by='day')

    smap_fl = list.files(path2smap, full.names=TRUE, pattern='.nc$')
    grafs_fl= list.files(path2grafs, full.names=TRUE, pattern='.nc$')
    lst_fl  = list.files(path2h8_lst, pattern='.tif$', full.names=TRUE)
    ndvi_fl = list.files(path2brdf_ndvi, full.names=TRUE, pattern='.tif$')

    # get only January data during 2016-2023
    month_idx  = which(format(DOI, '%m') == str_pad(m, 2, pad='0', side='left'))
    chosen_DOI = DOI[month_idx]

    # get files that are in the DOI
    smap_select_idx = as.Date(str_sub(smap_fl, -11, -4), '%Y%m%d') %in% chosen_DOI
    chosen_smap_fl  = smap_fl[smap_select_idx]

    grafs_select_idx= as.Date(str_sub(grafs_fl, -11, -4), '%Y%m%d') %in% chosen_DOI
    chosen_grafs_fl = grafs_fl[grafs_select_idx]

    lst_select_idx  = as.Date(str_sub(lst_fl, -50, -43), '%Y%m%d') %in% chosen_DOI
    chosen_lst_fl   = lst_fl[lst_select_idx]

    ndvi_select_idx = as.Date(str_sub(ndvi_fl, -35, -28), '%Y%m%d') %in% chosen_DOI
    chosen_ndvi_fl  = ndvi_fl[ndvi_select_idx]

comment = 
"
    ##################
    # smap max and min
    ##################

    print(paste0('processing smap max and min for month: ', str_pad(m, 2, pad='0', side='left')))
    print('----------------------------------------------')

    smap_stk  = rast(chosen_smap_fl)
    smap_quant= quantile(smap_stk, probs=c(0.025,0.975), na.rm=TRUE)

    smap_min  = smap_quant[[1]]
    smap_max  = smap_quant[[2]]

    writeRaster(smap_min, paste0(out_path, 'smap/smap_2016-2023_', str_pad(m, 2, pad='0', side='left'), '_min_0.025.tif'), overwrite=TRUE)
    writeRaster(smap_max, paste0(out_path, 'smap/smap_2016-2023_', str_pad(m, 2, pad='0', side='left'), '_max_0.975.tif'), overwrite=TRUE)
    
    rm(smap_stk)
"
    ###################
    # grafs max and min
    ###################

    print(paste0('processing grafs max and min for month: ', str_pad(m, 2, pad='0', side='left')))
    print('----------------------------------------------')

    # grafs has both vol and wetness layers; we only need vol
    # get only the odd number of layers
    grafs_stk  = rast(chosen_grafs_fl)
    grafs_stk  = grafs_stk[[seq(1, nlyr(grafs_stk), by=2)]]

    grafs_quant= quantile(grafs_stk, probs=c(0.025,0.975), na.rm=TRUE)

    grafs_min  = grafs_quant[[1]]
    grafs_max  = grafs_quant[[2]]

    writeRaster(grafs_min, paste0(out_path, 'grafs/grafs_2016-2023_', str_pad(m, 2, pad='0', side='left'), '_min_0.025.tif'), overwrite=TRUE)
    writeRaster(grafs_max, paste0(out_path, 'grafs/grafs_2016-2023_', str_pad(m, 2, pad='0', side='left'), '_max_0.975.tif'), overwrite=TRUE)
    
    rm(grafs_stk)

comment = 
"
    #################
    # lst max and min
    #################

    print(paste0('processing lst max and min for month: ', str_pad(m, 2, pad='0', side='left')))

    lst_stk   = rast(chosen_lst_fl)
    lst_quant = quantile(lst_stk, probs=c(0.025,0.975), na.rm=TRUE)

    lst_min   = lst_quant[[1]]
    lst_max   = lst_quant[[2]]

    writeRaster(lst_min, paste0(out_path, 'lst/lst_2016-2023_', str_pad(m, 2, pad='0', side='left'), '_10am_local_min_0.025.tif'), overwrite=TRUE)
    writeRaster(lst_max, paste0(out_path, 'lst/lst_2016-2023_', str_pad(m, 2, pad='0', side='left'), '_10am_local_max_0.975.tif'), overwrite=TRUE)
    
    rm(lst_stk)

    ##################
    # ndvi max and min
    ##################

    print(paste0('processing ndvi max and min for month: ', str_pad(m, 2, pad='0', side='left')))

    ndvi_stk  = rast(chosen_ndvi_fl)
    ndvi_quant= quantile(ndvi_stk, probs=c(0.025,0.975), na.rm=TRUE)

    ndvi_min  = ndvi_quant[[1]]
    ndvi_max  = ndvi_quant[[2]]

    writeRaster(ndvi_min, paste0(out_path, 'ndvi/ndvi_2016-2023_', str_pad(m, 2, pad='0', side='left'), '_min_0.025.tif'), overwrite=TRUE)
    writeRaster(ndvi_max, paste0(out_path, 'ndvi/ndvi_2016-2023_', str_pad(m, 2, pad='0', side='left'), '_max_0.975.tif'), overwrite=TRUE)

    rm(ndvi_stk)
"
}
