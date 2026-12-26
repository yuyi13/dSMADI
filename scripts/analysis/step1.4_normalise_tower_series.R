#!/usr/bin/env Rscript
# Script: 8_in_situ_norm.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 8_in_situ_norm.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/8_in_situ_norm.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   calculate in-situ conditional index for SMADI
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-11-17
# no runable code here, just for reference
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)
library(stringr)

site_df = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')

path2in_situ = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_extracted/in_situ/extracted/'
out_path     = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_extracted/in_situ/ci/'

if (!dir.exists(out_path)) dir.create(out_path, recursive=TRUE)

for (i in 1:nrow(site_df)){

    sitename = site_df$sitename[i]

    cat('Processing ', sitename, ' ...\n')

    smadi_df = read.csv(paste0(path2in_situ, sitename, '_extracted_data.csv'))
    time_utc = as.POSIXct(smadi_df$time_utc, format='%Y-%m-%d %H:%M', tz='UTC')
    smadi_df[smadi_df == -9999] = NA

    ci_df    = data.frame(matrix(nrow=nrow(smadi_df), ncol=5))
    colnames(ci_df) = c('time_utc', 'rsmci', 'rtci', 'vci', 'vci_ub')
    ci_df$time_utc  = smadi_df$time_utc

    for (m in 1:12){

        month_idx = which(format(time_utc, '%m') == str_pad(m, 2, pad='0', side='left'))

        sm_doi    = smadi_df$sm_in_situ[month_idx]
        sm_max    = quantile(sm_doi, probs=0.975, na.rm=TRUE)
        sm_min    = quantile(sm_doi, probs=0.025, na.rm=TRUE)
        rsmci_doi = (sm_max - sm_doi) / (sm_max - sm_min)
        rsmci_doi[rsmci_doi < 0.025] = 0.025; rsmci_doi[rsmci_doi > 0.975] = 0.975

        lst_doi   = smadi_df$lst_in_situ[month_idx]
        lst_max   = quantile(lst_doi, probs=0.975, na.rm=TRUE)
        lst_min   = quantile(lst_doi, probs=0.025, na.rm=TRUE)
        rtci_doi  = (lst_doi - lst_min) / (lst_max - lst_min)
        rtci_doi[rtci_doi < 0.025] = 0.025; rtci_doi[rtci_doi > 0.975] = 0.975

        ndvi_doi  = smadi_df$ndvi_nbar[month_idx]
        ndvi_max  = quantile(ndvi_doi, probs=0.975, na.rm=TRUE)
        ndvi_min  = quantile(ndvi_doi, probs=0.025, na.rm=TRUE)
        vci_doi   = (ndvi_doi - ndvi_min) / (ndvi_max - ndvi_min)
        vci_doi[vci_doi < 0.025] = 0.025; vci_doi[vci_doi > 0.975] = 0.975

        ndvi_ub_doi = smadi_df$ndvi_ub_100m[month_idx]
        ndvi_ub_max = quantile(ndvi_ub_doi, probs=0.975, na.rm=TRUE)
        ndvi_ub_min = quantile(ndvi_ub_doi, probs=0.025, na.rm=TRUE)
        vci_ub_doi  = (ndvi_ub_doi - ndvi_ub_min) / (ndvi_ub_max - ndvi_ub_min)
        vci_ub_doi[vci_ub_doi < 0.025] = 0.025; vci_ub_doi[vci_ub_doi > 0.975] = 0.975

        ci_df$rsmci[month_idx]    = round(rsmci_doi, 3)
        ci_df$rtci[month_idx]     = round(rtci_doi, 3)
        ci_df$vci[month_idx]      = round(vci_doi, 3)
        ci_df$vci_ub[month_idx]   = round(vci_ub_doi, 3)
    }

    ofile = paste0(out_path, sitename, '_ci_in_situ.csv')
    write.table(ci_df, ofile, row.names=FALSE, sep=',', quote=FALSE)
}
