#!/usr/bin/env Rscript
# Script: 8_sens_analysis.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 8_sens_analysis.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/8_sens_analysis.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   sensitivity analysis for each component of SMADI
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-09-14
# no runable code here, just for reference
##################################################################

# load essential libraries
source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(lubridate)

calc_smadi = function(smci, tci, vci){

    smadi_ts = smci[1:(length(smci)-14)] * tci[1:(length(tci)-14)] / vci[15:length(vci)]
    smadi_ts = c(smadi_ts, rep(NA, 14))

    return(smadi_ts)
}

sens_analysis = function(data, variable, change = 0.1){

    # the data should have columns: smci, tci, vci, smadi

    data_modified = data
    data_modified[[variable]] = data_modified[[variable]] * (1 + change)
    data_modified$smadi_new   = with(data_modified, calc_smadi(smci, tci, vci))
    
    outlier_idx = which(data_modified$smadi_new > 5)
    data_modified$smadi_new[outlier_idx] = 5

    percent_change = mean((data_modified$smadi_new - data$smadi) / data$smadi * 100, na.rm=TRUE)
    return(percent_change)
}

path2smadi = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_extracted/multi_scale/'

site_df    = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')

for (i in 1:nrow(site_df)){

    sitename = site_df$sitename[i]

    smadi_df = read.csv(paste0(path2smadi, sitename, '_extracted_data.csv'))
    smadi_df = smadi_df[,c('smci_10km', 'tci_5km', 'vci_5km', 'smadi_5km')]
    names(smadi_df) = c('smci', 'tci', 'vci', 'smadi')

    tci_perc_change  = sens_analysis(smadi_df, 'tci', 0.1)
    vci_perc_change  = sens_analysis(smadi_df, 'vci', 0.1)
    smci_perc_change = sens_analysis(smadi_df, 'smci', 0.1)

    print(sitename)
    print(list(tci_perc_change, vci_perc_change, smci_perc_change))
}
