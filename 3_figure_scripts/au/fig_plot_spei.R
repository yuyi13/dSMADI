#!/usr/bin/env Rscript
# Script: fig_plot_spei.R
# Objective: Reproduce the Australian dSMADI paper figure associated with fig_plot_spei.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External processed dSMADI products documented in the script body.
# Outputs: Publication figure files at paths documented in the script body.
# Usage: Rscript 3_figure_scripts/au/fig_plot_spei.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   Figs for MSWEP_GLEAM SPEI at different time scales
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-08-14
# no runable code here, just for reference
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)
library(stringr)
library(ncdf4)
library(pals)

path2spei_mswep  = '/scratch3/yu071/CEDA_UK/MSWEP_GLEAM/'
path2spei_chirps = '/scratch3/yu071/CEDA_UK/CHIRPS_GLEAM_amended/'

DOI = seq(as.Date('2016-01-01'), as.Date('2023-12-31'), by='day')

# spei at 1-month scale
spei_stk     = rast(paste0(path2spei_chirps, 'spei01.nc'))
doi_idx      = which(time(spei_stk) %in% DOI)
spei_stk_doi = spei_stk[[doi_idx]]

spei_stk_aus = crop(spei_stk_doi, ext(112, 154, -45, -10))

png('/datasets/work/d61-af-soilmoisture/work/agri_drought/figures/spei_chirps_gleam.png', width=5200, height=2800)

m = rbind(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12),
          c(13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24),
          c(25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36),
          c(37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48),
          c(49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60),
          c(61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72),
          c(73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, 84))

layout(m); par(mar = c(0.2,0.2,0.2,0.2)) # (1=bottom, 2=left, 3=top, 4=right).

for (k in 1:nlyr(spei_stk_aus)){

    # convert to raster object for plotting (I think it has a better display lol)
    rst_doi = raster(spei_stk_aus[[k]])
    rst_doi[rst_doi < -4] = -4; rst_doi[rst_doi > 4] = 4

    image(rst_doi, col=spectralRamp(64), zlim=c(-4,4),
          xlab = NA, ylab = NA, xaxt='n', yaxt='n')
    addCoastLines(Proj=PROJ_LATLON, Colour='black')
}

dev.off()
