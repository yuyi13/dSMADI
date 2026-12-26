#!/usr/bin/env Rscript
# Script: fig_16_rel_imp.R
# Objective: Plot continental and local relative-importance diagnostics for the agri_drought analysis.
# Author: Yi Yu (yi.yu.phd@gmail.com)
# Created: 2025-02-13
# Last updated: 2026-08-25
# Inputs: Relative-importance NetCDF rasters, the study-site CSV, and the boundary and ancillary spatial layers referenced below.
# Outputs: Relative-importance PNG figures and legend images written under /g/data/ym05/agri_drought/figures/.
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au/fig_16_relaimpo_scales.R
# Dependencies: function_SetupForGraphics.R, lubridate, ncdf4, terra, pals, RColorBrewer, viridis, ggsci, and fields.

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(lubridate)
library(ncdf4)
library(terra)
library(pals)
library(RColorBrewer)
library(viridis)
library(ggsci)

SCICOL = pal_nejm('default', alpha=0.4)(8)

###################################
## continential relative importance
###################################

create_dist_data = function(rast, ag_shp) {
    
    # Extract all values
    all_vals = values(rast)
    
    # Extract agricultural zone values using the mask
    ag_vals = values(mask(rast, ag_shp))
    
    return(list(
        continental = all_vals,
        agricultural = ag_vals
    ))
}

# Function to plot density distribution (continental vs. agricultural)
plot_distribution <- function(data, breaks = 30) {

    # Calculate the range for both distributions to set consistent breaks
    all_data <- c(data$continental, data$agricultural)
    data_range <- range(all_data, na.rm = TRUE)
    
    # Create consistent breaks for both histograms
    break_points <- seq(data_range[1], data_range[2], length.out = breaks + 1)
    
    # Calculate histograms with the same breaks for consistency
    cont_hist <- hist(data$continental, 
                     breaks = break_points, 
                     plot = FALSE)
    ag_hist <- hist(data$agricultural, 
                   breaks = break_points, 
                   plot = FALSE)
    
    # Find the maximum y value for setting plot limits
    y_max <- max(c(cont_hist$counts, ag_hist$counts))
    
    # Create the base plot with continental data
    hist(data$continental,
         breaks = break_points,
         main   = "",
         xlab   = "",
         ylab   = "",
         xlim   = c(0, 0.8),
         ylim   = c(0, 6e4),  # Add 10% padding to y-axis
         cex.axis = 2,
         col    = SCICOL[1],
         freq   = TRUE)  # freq=TRUE ensures we get counts, not densities
    
    # Add agricultural histogram
    hist(data$agricultural,
         breaks = break_points,
         add    = TRUE,
         col    = SCICOL[2],
         freq   = TRUE)
}

rel_imp_stk   = stack('/g/data/ym05/agri_drought/5_spatial_stats/relative_imp_aus/rel_imp_taylor_aus_weekly_5km.nc')
wheatbelt_shp = shapefile('/datasets/work/d61-af-soilmoisture/work/AUS_boundaries/grainbelt_bound/joined_belt.shp')

png('/g/data/ym05/agri_drought/figures/rel_imp_taylor_aus_weekly_5km.png', width=1300, height=800)

m = cbind(c(1, 2), c(3, 4), c(5, 6))
layout(m); par(family = 'Arial', mar = c(2, 2.5, 0.5, 0.5)) # (1=bottom, 2=left, 3=top, 4=right).

for (i in 1:3){

    rst = rel_imp_stk[[i]]
    rst_wheatbelt = mask(rst, wheatbelt_shp)

    cont_median = round(median(rst[], na.rm=TRUE), 2)
    agri_median = round(median(rst_wheatbelt[], na.rm=TRUE), 2)
    
    rst[rst > 0.8] = 0.8

    image(rst, col=viridis(64), zlim=c(0,0.8), xlab = NA, ylab = NA, xaxt='n', yaxt='n')
    addCoastLines(Proj=PROJ_LATLON, Colour='black')
    plot(wheatbelt_shp, add=TRUE, border='red', lwd=1.5)
    legend('topleft', legend=paste0('(', letters[(i)], ')'), bty='n', cex=2.5)
    legend('bottomleft', legend=c(paste0('Continental median = ', cont_median), 
                                paste0('Agricultural median = ', agri_median)), 
                                bty='n', cex=2.5)

    # plot density
    val_dist = create_dist_data(rst, wheatbelt_shp)
    plot_distribution(val_dist)

    legend('topleft', legend=paste0('(', letters[(i+3)], ')'), bty='n', cex=2.5)
    legend('topright',
           legend = c("Continental", "Agricultural"),
           fill   = SCICOL[1:2],
           border = 'black',
           bty = "n",
           cex = 2.5)
}

dev.off()

comment = 
"
# legend
png('/g/data/ym05/agri_drought/figures/legend.png', width=500, height=400)
library(fields)
par(family = 'Arial', cex = 2)
image.plot(rel_imp_stk[[1]], col=viridis(64), zlim=c(0,0.8), xlab = NA, ylab = NA, xaxt='n', yaxt='n')
dev.off()
"
#############################################
## local relative importance (raster version)
#############################################

# Function to plot density distribution (continental vs. agricultural)
plot_distribution <- function(data, breaks = 30) {

    # Calculate the range for both distributions to set consistent breaks
    all_data <- c(data[[1]], data[[2]], data[[3]])
    data_range <- range(all_data, na.rm = TRUE)
    
    # Create consistent breaks for both histograms
    break_points <- seq(data_range[1], data_range[2], length.out = breaks + 1)
    
    # Calculate histograms with the same breaks for consistency
    hist1 <- hist(data[[1]], 
                  breaks = break_points, 
                  plot = FALSE)
    hist2 <- hist(data[[2]], 
                  breaks = break_points, 
                  plot = FALSE)
    hist3 <- hist(data[[3]],
                  breaks = break_points,
                  plot = FALSE)
    
    # Find the maximum y value for setting plot limits
    y_max <- max(c(hist1$counts))
    
    # Create the base plot
    hist(data[[1]],
         breaks = break_points,
         main   = "",
         xlab   = "",
         ylab   = "",
         xlim   = c(0, 0.8),
         ylim   = c(0, 2.5e5),  # Add 10% padding to y-axis
         cex.axis = 2.5,
         col    = SCICOL[5],
         freq   = TRUE)  # freq=TRUE ensures we get counts, not densities
    
    hist(data[[2]],
         breaks = break_points,
         add    = TRUE,
         col    = SCICOL[6],
         freq   = TRUE)
    
    hist(data[[3]],
         breaks = break_points,
         add    = TRUE,
         col    = SCICOL[7],
         freq   = TRUE)
}

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(pals)
library(viridis)
library(ncdf4)
library(terra)

site_df = read.csv('/g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv')
irri    = rast('/g/data/ym05/agri_drought/irrigation_area/USGS_GFSAD_croplands_30m.tiff')
lc_100m = rast('/datasets/work/d61-af-soilmoisture/work/EO_collections/ESA/WorldCover/ESA_WorldCover_100m_v200.tif')

Calperum_ext = extent(140.5, 140.6, -34.5, -34.4) # Calperum cropland subset
Whroo_ext    = extent(144.6, 144.7, -36.5, -36.4) # Whroo cropland subset
#Yanco_ext   = extent(146.1, 146.2, -34.8, -34.7) # Yanco cropland subset
Yanco_ext    = extent(146.05, 146.15, -34.75, -34.65)

path2rel_imp = '/g/data/ym05/agri_drought/5_spatial_stats/relative_imp_local_fast/grafs_weekly/'

png('/g/data/ym05/agri_drought/figures/rel_imp_taylor_local.png', width=1600, height=1600)

m = rbind(c(1, 2, 3, 4), c(5, 6, 7, 8), c(9, 10, 11, 12), c(13, 14, 15, 16))
layout(m); par(family = 'Arial', mar = c(2, 2.5, 0.5, 0.5)) # (1=bottom, 2=left, 3=top, 4=right).

for (i_num in 1:4){

    if (i_num == 1) i = 1
    if (i_num == 2) i = 8
    if (i_num == 3) i = 10
    if (i_num == 4) i = 12

    sitename = site_df$sitename[i]
    impo_stk = rast(paste0(path2rel_imp, sitename, '_rel_imp_taylor_100m.nc'))

    # irrigation map is 30 m resolution, resample to 100 m
    #noncrop_aoi = project(lc_100m, impo_stk, method='near')
    #noncrop_aoi[noncrop_aoi == 30 | noncrop_aoi == 40] = NA

    #irri_aoi_1km  = aggregate(irri_aoi, fact=10, fun=max, na.rm=TRUE)
    #irri_aoi_poly = as.polygons(irri_aoi, na.rm=TRUE)

    ci_vals_list = list()

    for (k in 1:3){

        impo_rst    = impo_stk[[k]]

        #crop_region = mask(impo_rst, mask=noncrop_aoi, inverse=TRUE)
        #crop_vals   = values(crop_region)
        #crop_list[[k]] = crop_vals

        ci_vals = values(impo_rst)
        ci_vals_list[[k]] = ci_vals

        impo_rst[impo_rst > 0.6] = 0.6
        image(raster(impo_rst), col=viridis(64), zlim=c(0,0.8), xlab = NA, ylab = NA, xaxt='n', yaxt='n')

        #plot(noncrop_aoi, add=TRUE, col='grey', legend=FALSE)

        legend('topleft', legend=paste0('(', letters[((i_num-1)*4+k)], ')'), bty='n', cex=3.5)
    }

    plot_distribution(ci_vals_list)
    legend('topleft', legend=paste0('(', letters[((i_num-1)*4+4)], ')'), bty='n', cex=3.5)
    legend('topright',
           legend = c('rSMCI', 'rTCI', expression(VCI[lag])),
           fill   = SCICOL[5:7],
           border = 'black',
           bty = "n",
           cex = 3.5)
}

dev.off()

# legend
library(fields)
par(family = 'Arial', cex = 2)
image.plot(rel_imp_stk[[1]], col=vegeRamp(64), zlim=c(0,1), xlab = NA, ylab = NA, xaxt='n', yaxt='n')

#############################################
## local relative importance (without raster)
#############################################

# Function to plot density distribution (continental vs. agricultural)
plot_distribution <- function(data, breaks = 30) {

    # Calculate the range for both distributions to set consistent breaks
    all_data <- c(data[[1]], data[[2]], data[[3]])
    data_range <- range(all_data, na.rm = TRUE)
    
    # Create consistent breaks for both histograms
    break_points <- seq(data_range[1], data_range[2], length.out = breaks + 1)
    
    # Calculate histograms with the same breaks for consistency
    hist1 <- hist(data[[1]], 
                  breaks = break_points, 
                  plot = FALSE)
    hist2 <- hist(data[[2]], 
                  breaks = break_points, 
                  plot = FALSE)
    hist3 <- hist(data[[3]],
                  breaks = break_points,
                  plot = FALSE)
    
    # Find the maximum y value for setting plot limits
    y_max <- max(c(hist1$counts))
    
    # Create the base plot
    hist(data[[1]],
         breaks = break_points,
         main   = "",
         xlab   = "",
         ylab   = "",
         xlim   = c(0, 0.8),
         ylim   = c(0, 5.5e5),  # Add 10% padding to y-axis
         cex.axis = 4,
         col    = SCICOL[2],
         freq   = TRUE)  # freq=TRUE ensures we get counts, not densities
    
    hist(data[[2]],
         breaks = break_points,
         add    = TRUE,
         col    = SCICOL[1],
         freq   = TRUE)
    
    hist(data[[3]],
         breaks = break_points,
         add    = TRUE,
         col    = SCICOL[7],
         freq   = TRUE)
}

# Function to create legend plot
create_legend_plot <- function() {
    # Create an empty plot for legend
    plot(1, type = "n", axes = FALSE, xlab = "", ylab = "", 
         xlim = c(0, 1), ylim = c(0, 1))
    
    # Add centered legend
    legend('center',
           legend = c('rSMCI', 'rTCI', expression(VCI[lag])),
           fill   = SCICOL[c(2,1,7)],
           border = 'black',
           bty = "n",
           cex = 4,
           horiz = TRUE,  # Single row legend
           title = "",
           title.cex = 4)
}

library(pals)
library(viridis)
library(ncdf4)
library(terra)

add_site_pattern_label <- function(site_index, site_id, pattern_label, cex = 1) {
    usr <- par('usr')
    x_pos <- usr[1] + 0.1 * diff(usr[1:2])
    y_pos <- usr[4] - 0.05 * diff(usr[3:4])
    site_label <- paste0('(', letters[site_index], ') ', site_id, ' ')

    text(
        x = x_pos,
        y = y_pos,
        labels = site_label,
        adj = c(0, 1),
        cex = cex,
        col = 'black'
    )

    text(
        x = x_pos + strwidth(site_label, cex = cex, units = 'user'),
        y = y_pos,
        labels = paste0('("', pattern_label, '")'),
        adj = c(0, 1),
        cex = cex,
        col = 'dodgerblue4'
    )
}

# Qualitative modal-pattern labels for the local relative-importance histograms.
pattern_labels <- c(
    ALP = 'Shared',
    CPR = 'Bimodal',
    CUM = 'Shared',
    GAP = 'Shared',
    GIN = 'Bimodal',
    RIG = 'Bimodal',
    SAM = 'Bimodal',
    TUM = 'Shared',
    WAR = 'Shared',
    WHR = 'Bimodal',
    WOM = 'Bimodal',
    YNC = 'Bimodal'
)

site_df = read.csv('/g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv')
path2rel_imp = '/g/data/ym05/agri_drought/5_spatial_stats/relative_imp_local_fast/grafs_weekly/'

png('/g/data/ym05/agri_drought/figures/rel_imp_taylor_local.png', width=1800, height=1400)  # Increased height to accommodate legend

# Create layout matrix with space for legend at bottom
m = rbind(c(1, 2, 3, 4), 
          c(5, 6, 7, 8), 
          c(9, 10, 11, 12),
          c(0, 13, 13, 0))  # Legend plot centered in bottom row

layout(m, heights = c(1, 1, 1, 0.3))  # Make legend row shorter
par(family = 'Arial', mar = c(2, 6, 3, 2))  # Standard margins for data plots

for (i_num in 1:12){

    par(mgp = c(2, 2.5, 0)) 

    sitename = site_df$sitename[i_num]
    siteid   = site_df$siteid[i_num]
    impo_stk = rast(paste0(path2rel_imp, sitename, '_rel_imp_taylor_100m.nc'))

    impo_vals_list = list()

    for (k in 1:3){

        impo_rst = impo_stk[[k]]
        impo_vals  = values(impo_rst)
        impo_vals_list[[k]] = impo_vals
    }

    plot_distribution(impo_vals_list)

    # add box to agricultural sites
    # if (i_num == 6 | i_num == 10 | i_num == 12) box(lwd = 1)
    
    box (lwd = 1)
    add_site_pattern_label(i_num, siteid, pattern_labels[[siteid]], cex = 4)
}

# Add legend plot
par(family = 'Arial', mar = c(1, 1, 0, 1))  # Reduced margins for legend
create_legend_plot()

dev.off()
