#!/usr/bin/env Rscript
# Script: 8_r2_analysis_vioplot.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 8_r2_analysis_vioplot.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/8_r2_analysis_vioplot.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   corrleation of each component of SMADI
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-11-21
# no runable code here, just for reference
##################################################################

# need to run 8_in_situ_norm.R first
path2ci    = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_extracted/in_situ/ci/'
path2smadi = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_extracted/multi_scale/'

site_df    = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')

cor_df = data.frame(matrix(nrow=12, ncol=10))

for (i in 1:nrow(site_df)){

    sitename = site_df$sitename[i]
    smadi_df = read.csv(paste0(path2smadi, sitename, '_extracted_data.csv'))
    ci_df    = read.csv(paste0(path2ci, sitename, '_ci_in_situ.csv'))

    smadi_df = smadi_df[,c('rsmci_10km', 'rtci_5km', 'vci_5km', 'smadi_5km', 'rtci_100m', 'vci_ub_100m', 'smadi_ub_100m')]
    smadi_df = cbind(smadi_df, ci_df[,c('rsmci', 'rtci', 'vci_ub')])
    smadi_df$smadi_in_situ = ci_df$rsmci * ci_df$rtci / c(ci_df$vci_ub[15:length(ci_df$vci_ub)], rep(NA, 14))
    smadi_df$smadi_in_situ[smadi_df$smadi_in_situ > 5] = 5; smadi_df$smadi_in_situ[smadi_df$smadi_in_situ < 0] = 0

    # consider the time lag of vegetation
    smadi_df$vci_5km_lag     = c(smadi_df$vci_5km[15:length(smadi_df$vci_5km)], rep(NA, 14))
    smadi_df$vci_ub_100m_lag = c(smadi_df$vci_ub_100m[15:length(smadi_df$vci_ub_100m)], rep(NA, 14))
    smadi_df$vci_ub_lag      = c(smadi_df$vci_ub[15:length(smadi_df$vci_ub)], rep(NA, 14))

    smadi_df[smadi_df == 0 | smadi_df == Inf] = NA
    smadi_df = na.omit(smadi_df)

    # calculate correlation
    cor_5km       = cor(smadi_df$smadi_5km, smadi_df[,c('rsmci_10km', 'rtci_5km', 'vci_5km_lag')])
    cor_100m      = cor(smadi_df$smadi_ub_100m, smadi_df[,c('rsmci_10km', 'rtci_100m', 'vci_ub_100m_lag')])
    cor_in_situ   = cor(smadi_df$smadi_in_situ, smadi_df[,c('rsmci', 'rtci', 'vci_ub_lag')])

    cor_df[i,]    = c(sitename, round(cor_5km[1], 3), round(cor_5km[2], 3), round(cor_5km[3], 3), 
                      round(cor_100m[1], 3), round(cor_100m[2], 3), round(cor_100m[3], 3),
                      round(cor_in_situ[1], 3), round(cor_in_situ[2], 3), round(cor_in_situ[3], 3))
}

names(cor_df) = c('sitename', 'rsmci_10km_1', 'rtci_5km', 'vci_5km', 
                      'rsmci_10km_2', 'rtci_100m', 'vci_100m_1',
                      'rsmci_in_situ', 'rtci_in_situ', 'vci_100m_2')


cor_df$rsmci_10km_1 = as.numeric(cor_df$rsmci_10km_1)
cor_df$rtci_5km     = as.numeric(cor_df$rtci_5km)
cor_df$vci_5km      = as.numeric(cor_df$vci_5km)
cor_df$rsmci_10km_2 = as.numeric(cor_df$rsmci_10km_2)
cor_df$rtci_100m    = as.numeric(cor_df$rtci_100m)
cor_df$vci_100m_1   = as.numeric(cor_df$vci_100m_1)
cor_df$rsmci_in_situ = as.numeric(cor_df$rsmci_in_situ)
cor_df$rtci_in_situ  = as.numeric(cor_df$rtci_in_situ)
cor_df$vci_100m_2    = as.numeric(cor_df$vci_100m_2)

cor_df[,2:10] = (cor_df[,2:10]) ^ 2

# plot r2
library(vioplot)
library(ggsci)

SCICOL = pal_nejm('default', alpha=0.8)(4)

# function to add jittered points
add_jitter = function(x, y, color) {
    points(jitter(rep(x, length(y)) - 0.2, amount = 0.1), y, 
           pch = 19, cex = 3, col = adjustcolor(color))
}

png('/datasets/work/d61-af-soilmoisture/work/agri_drought/figures/r2_smadi_components.png', width = 1600, height = 800)

m = cbind(1,2,3)
layout(m); par(mar = c(2, 3, 1.5, 0.5))

# define groups and variables
groups <- c("5km", "100m", "in-situ")
variables <- c("rSMCI", "rTCI", "VCI")

# Create plots for each group
for (i in 1:3) {
    
    group_data = cor_df[, ((i-1)*3+2):(i*3+1)]
    colnames(group_data) = variables

    # set up the plot
    plot(NA, xlim = c(0.5, 3.5), ylim = c(0, 0.8),
         xlab = NA, ylab = NA, xaxt = 'n', cex.axis=3)

    for (j in 1:3) {
        # add violin plots
        vioplot(group_data[,j], at = j, side='right', add = TRUE, col = SCICOL[i])

        # add jittered points
        add_jitter(j, group_data[,j], col = SCICOL[i])
    }

    # add box plots; remove y-axis
    boxplot(group_data, outline = FALSE, add=TRUE,
            xlab = NA, ylab = NA, axes=FALSE,
            boxwex = 0.2, col = adjustcolor("white", alpha.f = 0.3))
}

dev.off()
