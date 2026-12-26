#!/usr/bin/env Rscript
# Script: fig_4_aus_pattern.R
# Objective: Reproduce the Australian dSMADI paper figure associated with fig_4_aus_pattern.R.
# Author: Yi Yu
# Created: 2026-03-29
# Last updated: 2026-08-25
# Inputs: External processed dSMADI products documented in the script body.
# Outputs: Publication figure files at paths documented in the script body.
# Usage: Rscript 3_figure_scripts/au/fig_4_aus_pattern.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   Figures for the analysis
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-08-17
# no runable code here, just for reference
##################################################################

##################################################################
# Fig. Continential SMADI for Australia
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)
library(pals)

path2smadi = '/g/data/ym05/agri_drought/1_smadi_aus_10amlocal_5km/monthly_logScaling/'
aus_bound     = vect('/g/data/yx97/aus_bounds/aus_adm/AUS_adm0.shp')
wheatbelt_shp = vect('/g/data/yx97/aus_bounds/grainbelt_bound/joined_belt.shp')

# entire australia for the period of 2016-2023
smadi_fl  = list.files(path2smadi, full.names=TRUE)

png('/g/data/ym05/agri_drought/figures/aus_smadi_10am_local_logScaling_with_wheatbelt.png', width=5200, height=3200)

m = rbind(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12),
          c(13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24),
          c(25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36),
          c(37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48),
          c(49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60),
          c(61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72),
          c(73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, 84),
          c(85, 86, 87, 88, 89, 90, 91, 92, 93, 94, 95, 96))

layout(m); par(mar = c(0.2,0.2,0.2,0.2)) # (1=bottom, 2=left, 3=top, 4=right).

for (k in 1:length(smadi_fl)){

    # convert to raster object for plotting (I think it has a better display lol)
    rst_doi = raster(smadi_fl[k])

    image(rst_doi, col=rev(spectralRamp(64)), zlim=c(0,1),
          xlab = NA, ylab = NA, xaxt='n', yaxt='n')
    plot(aus_bound, add=TRUE)
    plot(wheatbelt_shp, add=TRUE, border='red', lwd=6)
}

dev.off()
