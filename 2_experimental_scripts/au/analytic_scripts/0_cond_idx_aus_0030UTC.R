#!/usr/bin/env Rscript
# Script: 0_cond_idx_aus_0030UTC.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 0_cond_idx_aus_0030UTC.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/0_cond_idx_aus_0030UTC.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   cond index for Australia using 00:30 UTC LST data
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-07-01
# no runable code here, just for reference
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)
library(stringr)
library(parallel)

path2h8_lst    = '/datasets/work/d61-af-soilmoisture/work/SatelliteLST/ANU_calib_bom_cma/'
path2brdf_ndvi = '/datasets/work/d61-af-soilmoisture/work/MODIS_data/MCD43A4_BRDF/NDVI/'
path2smap      = '/datasets/work/d61-af-soilmoisture/work/SatelliteSM/SMAP/global_daily_0.1deg_v2/'

out_path       = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/'

DOI = seq(as.Date('2016-01-01'), as.Date('2023-12-31'), by='day')

# note we should use 0030 UTC data because that is equivalent to 10:30 local solar time (AEST)
lst_fl  = list.files(path2h8_lst, pattern='T0000-0050_AHI_ANU_LSTv1.4.1_AusSubset_CloudMasked.nc$', recursive=TRUE, full.names=TRUE)
ndvi_fl = list.files(path2brdf_ndvi, full.names=TRUE, pattern='.tif$')
smap_fl = list.files(path2smap, full.names=TRUE, pattern='.nc$')

# get files that are in the DOI
lst_select_idx  = as.Date(str_sub(lst_fl, -61, -54), '%Y%m%d') %in% DOI
lst_fl  = lst_fl[lst_select_idx]

ndvi_select_idx = as.Date(str_sub(ndvi_fl, -35, -28), '%Y%m%d') %in% DOI
ndvi_fl = ndvi_fl[ndvi_select_idx]

smap_select_idx = as.Date(str_sub(smap_fl, -11, -4), '%Y%m%d') %in% DOI
smap_fl = smap_fl[smap_select_idx]

#################
# lst max and min
#################
lst_stk = rast()

for (k in 1:length(lst_fl)){
    
    lst_single = rast(lst_fl[k])[[4]] # 0030 UTC
    lst_stk    = c(lst_stk, lst_single)
}

lst_quant = quantile(lst_stk, probs=c(0.025,0.975), na.rm=TRUE)

lst_min   = lst_quant[[1]]; writeRaster(lst_min, paste0(out_path, 'lst_min_0.025.tif'), overwrite=TRUE)
lst_max   = lst_quant[[2]]; writeRaster(lst_max, paste0(out_path, 'lst_max_0.975.tif'), overwrite=TRUE)

rm(lst_stk)

##################
# ndvi max and min
##################

print('processing ndvi max and min')

# divide DOI into four parts to save memory
ndvi_fl_1 = ndvi_fl[1:round(length(ndvi_fl)/4)+1]
ndvi_fl_2 = ndvi_fl[(round(length(ndvi_fl)/4)+2):round(length(ndvi_fl)/2)]
ndvi_fl_3 = ndvi_fl[(round(length(ndvi_fl)/2)+1):round(3*length(ndvi_fl)/4)]
ndvi_fl_4 = ndvi_fl[(round(3*length(ndvi_fl)/4)+1):length(ndvi_fl)]

ndvi_min = rast()
ndvi_max = rast()

for (i in 1:4){

    print(paste0('  --processing ndvi max and min part ', i))

    ndvi_fl   = get(paste0('ndvi_fl_', i))
    ndvi_stk  = rast(ndvi_fl)

    ndvi_quant= quantile(ndvi_stk, probs=c(0.025,0.975), na.rm=TRUE)

    ndvi_min  = c(ndvi_min, ndvi_quant[[1]])
    ndvi_max  = c(ndvi_max, ndvi_quant[[2]])

    rm(ndvi_stk)
}

ndvi_min_8yrs = app(ndvi_min, fun=min, na.rm=TRUE)
ndvi_max_8yrs = app(ndvi_max, fun=max, na.rm=TRUE)

writeRaster(ndvi_min_8yrs, paste0(out_path, 'ndvi_min_0.025.tif'), overwrite=TRUE)
writeRaster(ndvi_max_8yrs, paste0(out_path, 'ndvi_max_0.975.tif'), overwrite=TRUE)

##################
# smap max and min
##################

print('processing smap max and min')

smap_stk = rast()

for (k in 1:length(smap_fl)){
    
    smap_single = rast(smap_fl[k])
    smap_single = crop(smap_single, extent(112, 154, -45, -10))
    smap_stk    = c(smap_stk, smap_single)
}

smap_quant= quantile(smap_stk, probs=c(0.025,0.975), na.rm=TRUE)

smap_min  = smap_quant[[1]]; writeRaster(smap_min, paste0(out_path, 'smap_min_0.025.tif'), overwrite=TRUE)
smap_max  = smap_quant[[2]]; writeRaster(smap_max, paste0(out_path, 'smap_max_0.975.tif'), overwrite=TRUE)
