#!/usr/bin/env Rscript
# Script: fig_10_cia_plot.R
# Objective: Reproduce the Australian dSMADI paper figure associated with fig_10_cia_plot.R.
# Author: Yi Yu
# Created: 2026-03-26
# Last updated: 2026-08-25
# Inputs: External processed dSMADI products documented in the script body.
# Outputs: Publication figure files at paths documented in the script body.
# Usage: Rscript 3_figure_scripts/au/fig_10_cia_plot.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   Figures for the analysis
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-11-14
# no runable code here, just for reference
##################################################################

##################################################################
# Fig. Compare SMADI against CIs (from Landsat, H8 and MODIS)
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)
library(pals)

DOI = seq(as.Date('2019-07-01'), as.Date('2020-06-01'), by='month')

path2smadi_smap    = '/g/data/ym05/agri_drought/1_smadi_aus_10amlocal_5km/monthly_logScaling/'
path2smadi_down    = '/g/data/ym05/agri_drought/4_smadi_local_logScaling/S-GRAFS/monthly/ubestarfm/Yanco/'

path2rsmci_smap    = '/g/data/ym05/agri_drought/1_multi_ci_aus/rsmci/daily/'
path2rsmci_grafs   = '/g/data/ym05/agri_drought/4_multi_ci_local/Yanco/rsmci_grafs/daily/'
path2rtci_himawari = '/g/data/ym05/agri_drought/1_multi_ci_aus/rtci/daily/'
path2rtci_landsat  = '/g/data/ym05/agri_drought/4_Yanco_validation/ci_raw/rtci_landsat/'
path2vci_modis     = '/g/data/ym05/agri_drought/1_multi_ci_aus/vci/daily/'
path2vci_landsat   = '/g/data/ym05/agri_drought/4_Yanco_validation/ci_raw/vci_landsat/'

Yanco_ext = extent(146.07, 146.11, -34.74, -34.7) # Yanco cropland subset (CIA)

png('/g/data/ym05/agri_drought/figures/SMADI_local/Yanco_comparison_against_ci.png', width=4800, height=3200)

m = matrix(1:96, nrow=8, byrow=FALSE)

layout(m); par(mar = c(0.2,0.2,0.2,0.2)) # (1=bottom, 2=left, 3=top, 4=right).

for (k in 1:12){

    print(paste0('Processing ', DOI[k]))

    # smadi (smap)
    smadi_smap_rst    = rast(paste0(path2smadi_smap, format(DOI[k], '%Y%m01_SMADI_SMAP+Himawari+MODIS_monthly_5km_logScaling.nc')))
    smadi_smap_subset = crop(smadi_smap_rst, Yanco_ext)

    # smadi (s-grafs downscaled)
    smadi_down_stk    = rast(list.files(path2smadi_down, pattern=format(DOI[k], '%Y%m'), full.names=TRUE))
    smadi_down_rst    = crop(smadi_down_stk, Yanco_ext)

    # rsmci (smap)
    rsmci_smap_stk    = rast(list.files(path2rsmci_smap, pattern=format(DOI[k], '%Y%m'), full.names=TRUE))
    rsmci_smap_subset = crop(rsmci_smap_stk, Yanco_ext)
    rsmci_smap_rst    = app(rsmci_smap_subset, fun=quantile, probs=0.5, na.rm=TRUE)

    # rsmci (s-grafs)
    rsmci_grafs_stk    = rast(list.files(path2rsmci_grafs, pattern=format(DOI[k], '%Y%m'), full.names=TRUE))
    rsmci_grafs_subset = crop(rsmci_grafs_stk, Yanco_ext)
    rsmci_grafs_rst    = app(rsmci_grafs_subset, fun=quantile, probs=0.5, na.rm=TRUE)

    # rtci (h8)
    rtci_h8_stk     = rast(list.files(path2rtci_himawari, pattern=format(DOI[k], '%Y%m'), full.names=TRUE))
    rtci_h8_subset  = crop(rtci_h8_stk, Yanco_ext)
    rtci_h8_rst     = app(rtci_h8_subset, fun=quantile, probs=0.5, na.rm=TRUE)

    # rtci (landsat)
    rtci_lan_stk    = rast(list.files(path2rtci_landsat, pattern=format(DOI[k], '%Y%m'), full.names=TRUE))
    rtci_lan_subset = crop(rtci_lan_stk, Yanco_ext)
    if (nlyr(rtci_lan_subset) > 1){
        rtci_lan_rst = app(rtci_lan_subset, fun=quantile, probs=0.50, na.rm=TRUE)
    } else {
        rtci_lan_rst = rtci_lan_subset
    }
    
    # vci_lag (modis)
    vci_mod_stk    = rast(list.files(path2vci_modis, pattern=format(DOI[k]+14, '%Y%m'), full.names=TRUE))
    vci_mod_subset = crop(vci_mod_stk, Yanco_ext)
    vci_mod_rst    = app(vci_mod_subset, fun=quantile, probs=0.5, na.rm=TRUE)

    # vci_lag (landsat)
    vci_lan_stk    = rast(list.files(path2vci_landsat, pattern=format(DOI[k]+14, '%Y%m'), full.names=TRUE))
    vci_lan_subset = crop(vci_lan_stk, Yanco_ext)
    if (nlyr(vci_lan_subset) > 1){
        vci_lan_rst = app(vci_lan_subset, fun=quantile, probs=0.50, na.rm=TRUE)
    } else {
        vci_lan_rst = vci_lan_subset
    }

    image(raster(smadi_smap_subset), col=rev(spectralRamp(64)), zlim=c(0,1), xlab = NA, ylab = NA, xaxt='n', yaxt='n')
    image(raster(smadi_down_rst), col=rev(spectralRamp(64)), zlim=c(0,1), xlab = NA, ylab = NA, xaxt='n', yaxt='n')
    image(raster(rsmci_smap_rst), col=rev(spectralRamp(64)), zlim=c(0,1), xlab = NA, ylab = NA, xaxt='n', yaxt='n')
    image(raster(rsmci_grafs_rst), col=rev(spectralRamp(64)), zlim=c(0,1), xlab = NA, ylab = NA, xaxt='n', yaxt='n')
    image(raster(rtci_h8_rst), col=rev(spectralRamp(64)), zlim=c(0,1), xlab = NA, ylab = NA, xaxt='n', yaxt='n')
    image(raster(rtci_lan_rst), col=rev(spectralRamp(64)), zlim=c(0,1), xlab = NA, ylab = NA, xaxt='n', yaxt='n')
    image(raster(vci_mod_rst), col=spectralRamp(64), zlim=c(0,1), xlab = NA, ylab = NA, xaxt='n', yaxt='n')
    image(raster(vci_lan_rst), col=spectralRamp(64), zlim=c(0,1), xlab = NA, ylab = NA, xaxt='n', yaxt='n')
}

dev.off()
