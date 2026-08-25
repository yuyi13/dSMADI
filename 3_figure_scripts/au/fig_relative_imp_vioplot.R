#!/usr/bin/env Rscript
# Script: fig_relative_imp_vioplot.R
# Objective: Reproduce the Australian dSMADI paper figure associated with fig_relative_imp_vioplot.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External processed dSMADI products documented in the script body.
# Outputs: Publication figure files at paths documented in the script body.
# Usage: Rscript 3_figure_scripts/au/fig_relative_imp_vioplot.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   relative importance of each component of SMADI
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-11-17
# no runable code here, just for reference
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(lubridate)
library(relaimpo)
#library(dominanceanalysis)

# need to run 8_in_situ_norm.R first
path2ci    = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_extracted/in_situ/ci/'
path2smadi = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_extracted/multi_scale/'

site_df    = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')

rel_imp_df = data.frame(matrix(nrow=12, ncol=10))
#domin_df   = data.frame(matrix(nrow=12, ncol=10))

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

    # log-transform the variables to convert multiplicative relationship to additive
    smadi_5km_log_lm  = lm(log(smadi_5km) ~ log(rsmci_10km) + log(rtci_5km) + log(vci_5km_lag), data = smadi_df)
    smadi_100m_log_lm = lm(log(smadi_ub_100m) ~ log(rsmci_10km) + log(rtci_100m) + log(vci_ub_100m_lag), data = smadi_df)
    smadi_in_situ_log_lm = lm(log(smadi_in_situ) ~ log(rsmci) + log(rtci) + log(vci_ub_lag), data = smadi_df)

    # calculate relative importance
    rel_imp_5km       = calc.relimp(smadi_5km_log_lm, rela=TRUE)
    rel_imp_100m      = calc.relimp(smadi_100m_log_lm, rela=TRUE)
    rel_imp_in_situ   = calc.relimp(smadi_in_situ_log_lm, rela=TRUE)

    # dominace analysis
    #domin_5km         = dominanceAnalysis(smadi_5km_log_lm)
    #domin_100m        = dominanceAnalysis(smadi_100m_log_lm)
    #domin_in_situ     = dominanceAnalysis(smadi_in_situ_log_lm)

    rel_imp_df[i,]    = c(sitename, round(rel_imp_5km$lmg[1], 3), round(rel_imp_5km$lmg[2], 3), round(rel_imp_5km$lmg[3], 3), 
                          round(rel_imp_100m$lmg[1], 3), round(rel_imp_100m$lmg[2], 3), round(rel_imp_100m$lmg[3], 3),
                          round(rel_imp_in_situ$lmg[1], 3), round(rel_imp_in_situ$lmg[2], 3), round(rel_imp_in_situ$lmg[3], 3))

    #domin_df[i,]      = c(sitename, round(domin_5km$contribution.average$r2, 3), round(domin_100m$contribution.average$r2, 3),
    #                      round(domin_in_situ$contribution.average$r2, 3))
}

names(rel_imp_df) = c('sitename', 'rsmci_10km_log1', 'rtci_5km_log', 'vci_5km_log', 
                      'rsmci_10km_log2', 'rtci_100m_log', 'vci_100m_log',
                      'rsmci_in_situ_log', 'rtci_in_situ_log', 'vci_in_situ_log')

rel_imp_df$rsmci_10km_log1 = as.numeric(rel_imp_df$rsmci_10km_log1)
rel_imp_df$rtci_5km_log    = as.numeric(rel_imp_df$rtci_5km_log)
rel_imp_df$vci_5km_log     = as.numeric(rel_imp_df$vci_5km_log)
rel_imp_df$rsmci_10km_log2 = as.numeric(rel_imp_df$rsmci_10km_log2)
rel_imp_df$rtci_100m_log   = as.numeric(rel_imp_df$rtci_100m_log)
rel_imp_df$vci_100m_log    = as.numeric(rel_imp_df$vci_100m_log)
rel_imp_df$rsmci_in_situ_log = as.numeric(rel_imp_df$rsmci_in_situ_log)
rel_imp_df$rtci_in_situ_log  = as.numeric(rel_imp_df$rtci_in_situ_log)
rel_imp_df$vci_in_situ_log   = as.numeric(rel_imp_df$vci_in_situ_log)

# not too much difference
comment = "
names(domin_df)   = c('sitename', 'rsmci_10km_log1', 'rtci_5km_log', 'vci_5km_log', 
                      'rsmci_10km_log2', 'rtci_100m_log', 'vci_100m_log',
                      'rsmci_in_situ_log', 'rtci_in_situ_log', 'vci_in_situ_log')

domin_df$rsmci_10km_log1 = as.numeric(domin_df$rsmci_10km_log1)
domin_df$rtci_5km_log    = as.numeric(domin_df$rtci_5km_log)
domin_df$vci_5km_log    = as.numeric(domin_df$vci_5km_log)
domin_df$rsmci_10km_log2 = as.numeric(domin_df$rsmci_10km_log2)
domin_df$rtci_100m_log   = as.numeric(domin_df$rtci_100m_log)
domin_df$vci_100m_log   = as.numeric(domin_df$vci_100m_log)
domin_df$rsmci_in_situ_log = as.numeric(domin_df$rsmci_in_situ_log)
domin_df$rtci_in_situ_log  = as.numeric(domin_df$rtci_in_situ_log)
domin_df$vci_in_situ_log  = as.numeric(domin_df$vci_in_situ_log)

#write.table(domin_df, '/scratch/os22/yy4778/agri_drought_petrichor/4_smadi_extracted/domin_smadi_components.csv', quote=FALSE, sep=',', row.names=FALSE)
"

# plot the relative importance
library(vioplot)
library(ggsci)

SCICOL = pal_nejm('default', alpha=0.8)(4)

# function to add jittered points
add_jitter = function(x, y, color) {
    points(jitter(rep(x, length(y)) - 0.2, amount = 0.1), y, 
           pch = 19, cex = 3, col = adjustcolor(color))
}

png('/datasets/work/d61-af-soilmoisture/work/agri_drought/figures/relaimpo_smadi_components.png', width = 1600, height = 800)

m = cbind(1,2,3)
layout(m); par(mar = c(2, 3, 1.5, 0.5))

# define groups and variables
groups <- c("5km", "100m", "in-situ")
variables <- c("rSMCI", "rTCI", "VCI")

# Create plots for each group
for (i in 1:3) {
    
    group_data = rel_imp_df[, ((i-1)*3+2):(i*3+1)]
    colnames(group_data) = variables

    # set up the plot
    plot(NA, xlim = c(0.5, 3.5), ylim = c(0, 1), 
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
