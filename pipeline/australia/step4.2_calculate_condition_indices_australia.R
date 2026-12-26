#!/usr/bin/env Rscript
# Script: 1_calc_multi_ci_aus.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 1_calc_multi_ci_aus.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/1_calc_multi_ci_aus.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   calculate SMADI time series for Australia
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-08-17
# no runable code here, just for reference
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)
library(stringr)
library(foreach)
library(doParallel)

cl = makeCluster(20)
print(cl)
registerDoParallel(cl)

path2h8_lst    = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_himawari_lst_10am_local/'
path2brdf_ndvi = '/datasets/work/d61-af-soilmoisture/work/MODIS_data/MCD43A4_BRDF/NDVI/'
path2smap      = '/datasets/work/d61-af-soilmoisture/work/SatelliteSM/SMAP/global_daily_0.1deg_v2/'
path2cond      = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/aus/'

out_path_ci    = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/'

if (!dir.exists(paste0(out_path_ci, 'smci/daily'))) dir.create(paste0(out_path_ci, 'smci/daily'), recursive=TRUE)
if (!dir.exists(paste0(out_path_ci, 'rsmci/daily'))) dir.create(paste0(out_path_ci, 'rsmci/daily'), recursive=TRUE)
if (!dir.exists(paste0(out_path_ci, 'tci/daily'))) dir.create(paste0(out_path_ci, 'tci/daily'), recursive=TRUE)
if (!dir.exists(paste0(out_path_ci, 'rtci/daily'))) dir.create(paste0(out_path_ci, 'rtci/daily'), recursive=TRUE)
if (!dir.exists(paste0(out_path_ci, 'vci/daily'))) dir.create(paste0(out_path_ci, 'vci/daily'), recursive=TRUE)

DOI = seq(as.Date('2016-01-01'), as.Date('2024-01-14'), by='day')

foreach (k = 1:length(DOI), .packages=c('terra')) %dopar% {
#for (k in 1:length(DOI)) {

    print(paste0('Processing date: ', DOI[k]))
    month_str = format(DOI[k], '%m')

    # monthly condition index (remove climatology)
    smap_max = rast(paste0(path2cond, 'smap/smap_2016-2023_', month_str, '_max_0.975.tif')); smap_max = crop(smap_max, ext(112, 154, -45, -10))
    smap_min = rast(paste0(path2cond, 'smap/smap_2016-2023_', month_str, '_min_0.025.tif')); smap_min = crop(smap_min, ext(112, 154, -45, -10))
    lst_max  = rast(paste0(path2cond, 'lst/lst_2016-2023_', month_str, '_10am_local_max_0.975.tif'))
    lst_min  = rast(paste0(path2cond, 'lst/lst_2016-2023_', month_str, '_10am_local_min_0.025.tif'))
    ndvi_max = rast(paste0(path2cond, 'ndvi/ndvi_2016-2023_', month_str, '_max_0.975.tif'))
    ndvi_min = rast(paste0(path2cond, 'ndvi/ndvi_2016-2023_', month_str, '_min_0.025.tif'))

    # smap
    smap_file = paste0(path2smap, format(DOI[k], 'SMAP_L2SMP_10km_daily_%Y%m%d.nc'))
    if (file.exists(smap_file)) {
        smap = rast(smap_file)
        smap = crop(smap, ext(112, 154, -45, -10))
    } else {
        smap = rast(ext(112, 154, -45, -10), res=0.1, crs='EPSG:4326')
        smap[] = NA
    }

    # smci
    smci = (smap - smap_min) / (smap_max - smap_min)
    smci[smci < 0.025] = 0.025; smci[smci > 0.975] = 0.975
    smci = crop(smci, ext(112, 154, -45, -10))
    writeRaster(smci, paste0(out_path_ci, 'smci/daily/', format(DOI[k], '%Y%m%d'), '_SMCI_SMAP_daily_10km.tif'), overwrite=TRUE)
    file.remove(paste0(out_path_ci, 'smci/daily/', format(DOI[k], '%Y%m%d'), '_SMCI_SMAP_daily_10km.tif.aux.json'))

    # reversed smci
    rsmci = (smap_max - smap) / (smap_max - smap_min)
    rsmci[rsmci < 0.025] = 0.025; rsmci[rsmci > 0.975] = 0.975
    rsmci = crop(rsmci, ext(112, 154, -45, -10))
    writeRaster(rsmci, paste0(out_path_ci, 'rsmci/daily/', format(DOI[k], '%Y%m%d'), '_rSMCI_SMAP_daily_10km.tif'), overwrite=TRUE)
    #file.remove(paste0(out_path_ci, 'rsmci/daily/', format(DOI[k], '%Y%m%d'), '_rSMCI_SMAP_daily_10km.tif.aux.json'))

    # note we use pre-composited lst data (10 am local solar time everywhere)
    lst_file = paste0(path2h8_lst, format(DOI[k], '%Y%m%d_AHI_ANU_LSTv1.4.1_10am_local_mosaiced.tif'))
    if (file.exists(lst_file)) {
        lst = rast(lst_file)
    } else {
        lst = rast(ext(112, 154, -45, -10), res=0.02, crs='EPSG:4326')
        lst[] = NA
    }
    
    # tci
    tci  = (lst_max - lst) / (lst_max - lst_min)
    tci[tci < 0.025] = 0.025; tci[tci > 0.975] = 0.975
    writeRaster(tci, paste0(out_path_ci, 'tci/daily/', format(DOI[k], '%Y%m%d'), '_TCI_Himawari_daily_2km.tif'), overwrite=TRUE)
    
    # reversed tci
    rtci = (lst - lst_min) / (lst_max - lst_min)
    rtci[rtci < 0.025] = 0.025; rtci[rtci > 0.975] = 0.975
    writeRaster(rtci, paste0(out_path_ci, 'rtci/daily/', format(DOI[k], '%Y%m%d'), '_rTCI_Himawari_daily_2km.tif'), overwrite=TRUE)

    # ndvi
    ndvi_file = paste0(path2brdf_ndvi, format(DOI[k], '%Y%m%d_MCD43A4_NDVI_AusSubset.tif'))
    if (file.exists(ndvi_file)) {
        ndvi = rast(ndvi_file)
    } else {
        ndvi = rast(ext(112, 154, -45, -10), res=0.005, crs='EPSG:4326')
        ndvi[] = NA
    }

    vci  = (ndvi - ndvi_min) / (ndvi_max - ndvi_min)
    vci[vci < 0.025] = 0.025; vci[vci > 0.975] = 0.975
    writeRaster(vci, paste0(out_path_ci, 'vci/daily/', format(DOI[k], '%Y%m%d'), '_VCI_MODIS_daily_500m.tif'), overwrite=TRUE)
}
