#!/usr/bin/env Rscript
# Script: fig6_7_scatterplots.R
# Objective: Create 12-panel scatterplots comparing in situ and satellite/downscaled LST and NDVI values at the study sites.
# Author: Yi Yu (yi.yu.phd@gmail.com)
# Created: 2024-09-18
# Last updated: 2026-08-25
# Inputs: /g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv; per-site extracted comparison tables in /g/data/ym05/agri_drought/4_smadi_extracted/in_situ/extracted/
# Outputs: /g/data/ym05/agri_drought/figures/lst_scatterplot.png; /g/data/ym05/agri_drought/figures/ndvi_scatterplot.png
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au/fig_s4+s5_scatterplots.R
# Dependencies: R packages: pals, stringr, ggsci

library(pals)
library(stringr)
library(ggsci)

path2smadi_extract = '/g/data/ym05/agri_drought/4_smadi_extracted/in_situ/extracted/'

site_df = read.csv('/g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv')

SCICOL = pal_nejm('default', alpha=1)(4)
POINT_BORDER_COL = 'grey80'

png('/g/data/ym05/agri_drought/figures/lst_scatterplot.png', width=1500, height=1000)

m = rbind(c(1,2,3,4), c(5,6,7,8), c(9,10,11,12))
layout(m); par(family = "Arial", mar = c(2.5, 3.5, 1.5, 0.5), mgp = c(3, 1.6, 0))

for (i in 1:12){

    siteid = site_df$siteid[i]

    data_df = read.csv(paste0(path2smadi_extract, site_df$sitename[i], '_extracted_data.csv'))
    lst_df  = data_df[,c('time_utc', 'lst_in_situ', 'lst_h8', 'lst_100m')]
    
    outlier_idx = which(abs(lst_df$lst_h8 - lst_df$lst_in_situ) > 10 | abs(lst_df$lst_100m - lst_df$lst_in_situ) > 10)
    if (length(outlier_idx) > 0) lst_df = lst_df[-outlier_idx,]

    lst_df  = na.omit(lst_df)

    # himawari lst
    bias_t   = mean(lst_df$lst_h8 - lst_df$lst_in_situ)
    ubrmse_t = sd(lst_df$lst_h8 - lst_df$lst_in_situ)
    cor_t    = cor(lst_df$lst_h8, lst_df$lst_in_situ)

    # downscaled lst
    bias_d   = mean(lst_df$lst_100m - lst_df$lst_in_situ)
    ubrmse_d = sd(lst_df$lst_100m - lst_df$lst_in_situ)
    cor_d    = cor(lst_df$lst_100m, lst_df$lst_in_situ)

    plot(lst_df$lst_in_situ, lst_df$lst_h8, xlim=c(265,330), ylim=c(265,330), xlab = NA, ylab = NA, 
         pch=24, bg=SCICOL[1], col=POINT_BORDER_COL, cex=2, cex.lab=1.5, cex.axis=2)
    points(lst_df$lst_in_situ, lst_df$lst_100m, pch=21, bg=SCICOL[2], col=POINT_BORDER_COL, cex=2)
    
    abline(a=0, b=1)
    legend(x=260, y=333, legend=paste0('(', letters[i], ') ', siteid, ' (N = ', nrow(lst_df), ')'), bty = 'n', cex=2)
    legend(x=266, y=324, legend=c('Himawari', paste0('Bias = ', round(bias_t, 2)), paste0('ubRMSE = ', round(ubrmse_t, 2)),
          paste0('R = ', round(cor_t, 2))), cex=2, text.col='black', col = c(POINT_BORDER_COL, NA, NA, NA),
          pt.bg = c(SCICOL[1], NA, NA, NA), pch = c(24, NA, NA, NA))

    legend('bottomright', legend=c('ubESTARFM', paste0('Bias = ', round(bias_d, 2)), paste0('ubRMSE = ', round(ubrmse_d, 2)),
          paste0('R = ', round(cor_d, 2))), cex=2, text.col='black', col = c(POINT_BORDER_COL, NA, NA, NA),
          pt.bg = c(SCICOL[2], NA, NA, NA), pch = c(21, NA, NA, NA))
}

dev.off()

png('/g/data/ym05/agri_drought/figures/ndvi_scatterplot.png', width=1500, height=1000)

m = rbind(c(1,2,3,4), c(5,6,7,8), c(9,10,11,12))
layout(m); par(family = "Arial", mar = c(2.5, 3.5, 1.5, 0.5), mgp = c(3, 1.6, 0))

for (i in 1:12){

    siteid = site_df$siteid[i]

    data_df = read.csv(paste0(path2smadi_extract, site_df$sitename[i], '_extracted_data.csv'))
    ndvi_df = data_df[,c('time_utc', 'ndvi_nbar', 'ndvi_100m', 'ndvi_ub_100m')]
    
    outlier_idx = which(abs(ndvi_df$ndvi_100m - ndvi_df$ndvi_nbar) > 0.2 | abs(ndvi_df$ndvi_ub_100m - ndvi_df$ndvi_nbar) > 0.2)
    if (length(outlier_idx) > 0) ndvi_df = ndvi_df[-outlier_idx,]

    ndvi_df = na.omit(ndvi_df)

    # estarfm ndvi
    bias_vi   = mean(ndvi_df$ndvi_100m - ndvi_df$ndvi_nbar)
    ubrmse_vi = sd(ndvi_df$ndvi_100m - ndvi_df$ndvi_nbar)
    cor_vi    = cor(ndvi_df$ndvi_100m, ndvi_df$ndvi_nbar)

    # ubestarfm ndvi
    bias_vi_d   = mean(ndvi_df$ndvi_ub_100m - ndvi_df$ndvi_nbar)
    ubrmse_vi_d = sd(ndvi_df$ndvi_ub_100m - ndvi_df$ndvi_nbar)
    cor_vi_d    = cor(ndvi_df$ndvi_ub_100m, ndvi_df$ndvi_nbar)

    plot(ndvi_df$ndvi_nbar, ndvi_df$ndvi_100m, xlim=c(0,1), ylim=c(0,1), xlab = NA, ylab = NA, 
         pch=24, bg=SCICOL[1], col=POINT_BORDER_COL, cex=2, cex.lab=1.5, cex.axis=2)
    points(ndvi_df$ndvi_nbar, ndvi_df$ndvi_ub_100m, pch=21, bg=SCICOL[2], col=POINT_BORDER_COL, cex=2)

    abline(a=0, b=1)
    legend(x=(-0.08), y=1.05, legend=paste0('(', letters[i], ') ', siteid, ' (N = ', nrow(ndvi_df), ')'), bty = 'n', cex=2)
    legend(x=0.01, y=0.915, legend=c('ESTRAFM', paste0('Bias = ', round(bias_vi, 2)), paste0('ubRMSE = ', round(ubrmse_vi, 2)),
          paste0('R = ', round(cor_vi, 2))), cex=2, text.col='black', col = c(POINT_BORDER_COL, NA, NA, NA),
          pt.bg = c(SCICOL[1], NA, NA, NA), pch = c(24, NA, NA, NA))

    legend('bottomright', legend=c('ubESTARFM', paste0('Bias = ', round(bias_vi_d, 2)), paste0('ubRMSE = ', round(ubrmse_vi_d, 2)),
          paste0('R = ', round(cor_vi_d, 2))), cex=2, text.col='black', col = c(POINT_BORDER_COL, NA, NA, NA),
          pt.bg = c(SCICOL[2], NA, NA, NA), pch = c(21, NA, NA, NA))
}

dev.off()
