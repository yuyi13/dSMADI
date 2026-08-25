#!/usr/bin/env Rscript
# Script: 2_climate_anomaly.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 2_climate_anomaly.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/2_climate_anomaly.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   climate anomaly 2000-2022
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-07-03
# no runable code here, just for reference
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)

path2rain  = '/datasets/work/d61-af-soilmoisture/work/ANUClimate/month/rain/'
path2vpd   = '/datasets/work/d61-af-soilmoisture/work/ANUClimate/month/vpd/'

out_path   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/climate/'

DOI = seq(as.Date('2000-01-01'), as.Date('2022-12-01'), by='month')

which_sep = which(format(DOI, '%m') == '09')
which_oct = which(format(DOI, '%m') == '10')
which_nov = which(format(DOI, '%m') == '11')
which_dec = which(format(DOI, '%m') == '12')

DOI_sep   = DOI[which_sep]
DOI_oct   = DOI[which_oct]
DOI_nov   = DOI[which_nov]
DOI_dec   = DOI[which_dec]

rain_sep  = rast(paste0(path2rain, format(DOI_sep, '%Y/ANUClimate_v2-0_rain_daily_%Y%m'), '.nc'))
rain_oct  = rast(paste0(path2rain, format(DOI_oct, '%Y/ANUClimate_v2-0_rain_daily_%Y%m'), '.nc'))
rain_nov  = rast(paste0(path2rain, format(DOI_nov, '%Y/ANUClimate_v2-0_rain_daily_%Y%m'), '.nc'))
rain_dec  = rast(paste0(path2rain, format(DOI_dec, '%Y/ANUClimate_v2-0_rain_daily_%Y%m'), '.nc'))

vpd_sep   = rast(paste0(path2vpd, format(DOI_sep, '%Y/ANUClimate_v2-0_vpd_daily_%Y%m'), '.nc'))
vpd_oct   = rast(paste0(path2vpd, format(DOI_oct, '%Y/ANUClimate_v2-0_vpd_daily_%Y%m'), '.nc'))
vpd_nov   = rast(paste0(path2vpd, format(DOI_nov, '%Y/ANUClimate_v2-0_vpd_daily_%Y%m'), '.nc'))
vpd_dec   = rast(paste0(path2vpd, format(DOI_dec, '%Y/ANUClimate_v2-0_vpd_daily_%Y%m'), '.nc'))

rain_sep_mean = app(rain_sep, mean, na.rm=TRUE); writeRaster(rain_sep_mean, file.path(out_path, 'rain_09_mean.tif'))
rain_oct_mean = app(rain_oct, mean, na.rm=TRUE); writeRaster(rain_oct_mean, file.path(out_path, 'rain_10_mean.tif'))
rain_nov_mean = app(rain_nov, mean, na.rm=TRUE); writeRaster(rain_nov_mean, file.path(out_path, 'rain_11_mean.tif'))
rain_dec_mean = app(rain_dec, mean, na.rm=TRUE); writeRaster(rain_dec_mean, file.path(out_path, 'rain_12_mean.tif'))

vpd_sep_mean  = app(vpd_sep, mean, na.rm=TRUE); writeRaster(vpd_sep_mean, file.path(out_path, 'vpd_09_mean.tif'))
vpd_oct_mean  = app(vpd_oct, mean, na.rm=TRUE); writeRaster(vpd_oct_mean, file.path(out_path, 'vpd_10_mean.tif'))
vpd_nov_mean  = app(vpd_nov, mean, na.rm=TRUE); writeRaster(vpd_nov_mean, file.path(out_path, 'vpd_11_mean.tif'))
vpd_dec_mean  = app(vpd_dec, mean, na.rm=TRUE); writeRaster(vpd_dec_mean, file.path(out_path, 'vpd_12_mean.tif'))
