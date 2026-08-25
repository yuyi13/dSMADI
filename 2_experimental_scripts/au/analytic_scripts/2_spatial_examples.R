#!/usr/bin/env Rscript
# Script: 2_spatial_examples.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 2_spatial_examples.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/2_spatial_examples.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   plot spatial examples for Yanco
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-05-27
# no runable code here, just for reference
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)
library(pals)

spectralRamp = colorRampPalette(RColorBrewer::brewer.pal(11, 'Spectral'))

roi_100m = rast(ext(146,147,-35.3,-34.3), res=0.001, crs=PROJ_LATLON)

# data paths
path2lan_lst   = '/datasets/work/d61-af-soilmoisture/work/model_averaging/1_downscaled_data/lst_cloudrm/'
path2lan_ndvi  = '/datasets/work/d61-af-soilmoisture/work/model_averaging/1_downscaled_data/ndvi/'
path2smadi     = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi/'
path2cond_idx  = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/'
path2flux      = '/datasets/work/d61-af-soilmoisture/work/agri_drought/AusEFlux/'
path2cmrset_et = '/datasets/work/d61-af-soilmoisture/work/model_averaging/CMRSET_ET/'

# read conditional index
lst_max   = rast(paste0(path2cond_idx, 'lst_max.tif'))
lst_min   = rast(paste0(path2cond_idx, 'lst_min.tif'))
lst_mean  = rast(paste0(path2cond_idx, 'lst_mean.tif'))
ndvi_max  = rast(paste0(path2cond_idx, 'ndvi_max.tif'))
ndvi_min  = rast(paste0(path2cond_idx, 'ndvi_min.tif'))
ndvi_mean = rast(paste0(path2cond_idx, 'ndvi_mean.tif'))

# smadi
smadi_ts  = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/2_time_series/Yanco_extracted_smadi_data.csv')
smadi_ts  = na.omit(smadi_ts)

# gpp
gpp       = rast(paste0(path2flux, 'AusEFlux_GPP_2003_2022_1km_quantiles_v1.1.nc'))

tci_stk   = rast()
vci_stk   = rast()
smadi_stk = rast()

lst_anomaly_stk  = rast()
ndvi_anomaly_stk = rast()

gpp_stk   = rast()
et_stk    = rast()

for (yyyy in 2016:2021){

    summer_january = which(format(as.Date(smadi_ts$time), '%Y%m') == paste0(yyyy, '01'))
    DOI   = as.Date(smadi_ts$time[summer_january], '%Y-%m-%d')
    
    # temperature conditional index
    lst         = rast(paste0(path2lan_lst, 'ubESTARFM_LST_daytime_', format(DOI, '%Y%m%d'), '.tif'))
    lst_monthly = app(lst, fun=mean, na.rm=TRUE)
    tci_monthly = (lst_monthly - lst_min) / (lst_max - lst_min)
    tci_stk     = c(tci_stk, tci_monthly)

    # lst anomaly
    lst_anomaly = lst_monthly - lst_mean
    lst_anomaly_stk = c(lst_anomaly_stk, lst_anomaly)

    # vegetation response has a 2-week lag
    ndvi         = rast(paste0(path2lan_ndvi, 'ESTARFM_NDVI_NBAR_cloudrm_', format(DOI+14, '%Y%m%d'), '.tif'))
    ndvi_monthly = app(ndvi, fun=mean, na.rm=TRUE)
    vci_monthly  = (ndvi_monthly - ndvi_min) / (ndvi_max - ndvi_min)
    vci_stk      = c(vci_stk, vci_monthly)

    # ndvi anomaly
    ndvi_anomaly = ndvi_monthly - ndvi_mean
    ndvi_anomaly_stk = c(ndvi_anomaly_stk, ndvi_anomaly)

    # smadi
    smadi         = rast(paste0(path2smadi, 'SMADI_Landsat_100m_', format(DOI, '%Y%m%d'), '.tif'))
    smadi_monthly = app(smadi, fun=mean, na.rm=TRUE)
    smadi_stk     = c(smadi_stk, smadi_monthly)

    # gpp
    gpp_idx = which(format(time(gpp), '%Y%m') == format(DOI[1], '%Y%m')) # DOI contains several dates and we only need one
    gpp_doi = crop(gpp[[gpp_idx[2]]], ext(roi_100m))
    gpp_stk = c(gpp_stk, gpp_doi)

    # cmrset et
    et_doi  = rast(paste0(path2cmrset_et, 'CMRSET_Landsat_ET_', format(DOI[1], '%Y_%m_01'), '.tif'))
    et_stk  = c(et_stk, et_doi)
}

png('/datasets/work/d61-af-soilmoisture/work/agri_drought/figures/Yanco_TCI_2016_2021.png', width=1600, height=1200)
plot(tci_stk, range=c(0.4,1), col=TemperatureRamp(64), cex.main=2.5, mar=c(2,2,2,2))
dev.off()

png('/datasets/work/d61-af-soilmoisture/work/agri_drought/figures/Yanco_VCI_2016_2021.png', width=1600, height=1200)
plot(vci_stk, range=c(0,1), col=rev(coolwarm(64)), cex.main=2.5, mar=c(2,2,2,2))
dev.off()

png('/datasets/work/d61-af-soilmoisture/work/agri_drought/figures/Yanco_SMADI_2016_2021.png', width=1600, height=1200)
plot(smadi_stk, range=c(0,5), col=rev(spectralRamp(64)), cex.main=2.5, mar=c(2,2,2,2))
dev.off()

png('/datasets/work/d61-af-soilmoisture/work/agri_drought/figures/Yanco_LST_anomaly_2016_2021.png', width=1600, height=1200)
plot(lst_anomaly_stk, range=c(0,30), col=TemperatureRamp(64), cex.main=2.5, mar=c(2,2,2,2))
dev.off()

ndvi_anomaly_stk[ndvi_anomaly_stk < -0.2] = -0.2; ndvi_anomaly_stk[ndvi_anomaly_stk > 0.2] = 0.2
png('/datasets/work/d61-af-soilmoisture/work/agri_drought/figures/Yanco_NDVI_anomaly_2016_2021.png', width=1600, height=1200)
plot(ndvi_anomaly_stk, range=c(-0.2,0.2), col=rev(coolwarm(64)), cex.main=2.5, mar=c(2,2,2,2))
dev.off()

png('/datasets/work/d61-af-soilmoisture/work/agri_drought/figures/Yanco_GPP_2016_2021.png', width=1600, height=1200)
plot(gpp_stk, range=c(0,160), col=spectralRamp(64), cex.main=2.5, mar=c(2,2,2,2))
dev.off()

png('/datasets/work/d61-af-soilmoisture/work/agri_drought/figures/Yanco_ET_2016_2021.png', width=1600, height=1200)
plot(et_stk, range=c(0,7), col=spectralRamp(64), cex.main=2.5, mar=c(2,2,2,2))
dev.off()
