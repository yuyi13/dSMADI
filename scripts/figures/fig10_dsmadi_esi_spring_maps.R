#!/usr/bin/env Rscript
# Script: fig_11_esi_compare.R
# Objective: Reproduce the Australian dSMADI paper figure associated with fig_11_esi_compare.R.
# Author: Yi Yu
# Created: 2026-03-29
# Last updated: 2026-08-25
# Inputs: External processed dSMADI products documented in the script body.
# Outputs: Publication figure files at paths documented in the script body.
# Usage: Rscript 3_figure_scripts/au/fig_11_esi_compare.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   Compare ESI and dSMADI with zoom insets
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-08-18
# Modified to include 4x4 matrix with zoomed areas
##################################################################

# Load required libraries
library(ncdf4)
library(terra)
library(raster)
library(RColorBrewer)

# Set color ramp
spectralRamp = colorRampPalette(RColorBrewer::brewer.pal(11, 'Spectral'))

# Define the specific dates to compare
target_dates = c("2018-09-21", "2019-09-27", "2020-09-11", "2023-09-22")
target_dates_formatted = format(as.Date(target_dates), "%d %b %Y")

# Define zoom extent (xmin, xmax, ymin, ymax)
zoom_ext = c(146.05, 146.15, -34.75, -34.65)
cia_ext  = c(146.07, 146.11, -34.74, -34.7)

# Base directories
BASE_SMADI_DIR = "/g/data/ym05/agri_drought/4_smadi_local_logScaling/S-GRAFS/weekly/ubestarfm"
BASE_ESI_DIR = "/g/data/ym05/agri_drought/7_esi_local/weekly"
site_name = "Yanco"
output_path = "/g/data/ym05/agri_drought/figures/SMADI_local/spatial_pattern_comparison_zoom.png"

# Construct site-specific directories
smadi_dir = file.path(BASE_SMADI_DIR, site_name)
esi_dir = file.path(BASE_ESI_DIR, site_name)

# Function to find file for a specific date
find_file_for_date = function(directory, target_date, file_extension) {
    files = list.files(directory, pattern = paste0("\\.", file_extension, "$"), full.names = TRUE)
    
    # Extract dates from filenames
    date_pattern = "\\d{8}"
    dates_in_files = regmatches(basename(files), regexpr(date_pattern, basename(files)))
    file_dates = as.Date(dates_in_files, format = "%Y%m%d")
    
    # Find matching date
    target_date_obj = as.Date(target_date)
    matching_idx = which(file_dates == target_date_obj)
    
    if (length(matching_idx) == 1) {
        return(files[matching_idx])
    } else if (length(matching_idx) == 0) {
        cat(sprintf("Warning: No file found for date %s in %s\n", target_date, directory))
        return(NULL)
    } else {
        cat(sprintf("Warning: Multiple files found for date %s, using first match\n", target_date))
        return(files[matching_idx[1]])
    }
}

# Find files for each target date
smadi_files = character()
esi_files = character()
valid_dates = character()
valid_dates_formatted = character()

for (i in 1:length(target_dates)) {
    target_date = target_dates[i]
    
    smadi_file = find_file_for_date(smadi_dir, target_date, "nc")
    esi_file = find_file_for_date(esi_dir, target_date, "tif")
    
    if (!is.null(smadi_file) && !is.null(esi_file)) {
        smadi_files = c(smadi_files, smadi_file)
        esi_files = c(esi_files, esi_file)
        valid_dates = c(valid_dates, target_date)
        valid_dates_formatted = c(valid_dates_formatted, target_dates_formatted[i])
    }
}

if (length(valid_dates) == 0) {
    stop("No matching SMADI-ESI pairs found for any target dates")
}

cat(sprintf("Found %d valid date pairs for comparison\n", length(valid_dates)))
for (i in 1:length(valid_dates)) {
    cat(sprintf("  %s: %s\n", valid_dates_formatted[i], valid_dates[i]))
}

# Load and prepare rasters for all dates
smadi_rasters = list()
resi_rasters = list()
smadi_zoom_rasters = list()
resi_zoom_rasters = list()

for (i in 1:length(valid_dates)) {
    cat(sprintf("Loading rasters for %s...\n", valid_dates_formatted[i]))
    
    # Load SMADI
    smadi_raster = rast(smadi_files[i])
    smadi_rasters[[i]] = smadi_raster
    
    # Create zoomed SMADI
    smadi_zoom = crop(smadi_raster, zoom_ext)
    smadi_zoom_rasters[[i]] = smadi_zoom
    
    # Load ESI and reverse it (rESI = 1 - ESI)
    esi_raster = rast(esi_files[i])
    resi_raster = 1 - esi_raster
    resi_rasters[[i]] = resi_raster
    
    # Create zoomed rESI
    resi_zoom = crop(resi_raster, zoom_ext)
    resi_zoom_rasters[[i]] = resi_zoom
}

# Calculate common range for both datasets
common_min = 0
common_max = 1

cat(sprintf("Common value range: %.3f to %.3f\n", common_min, common_max))

# Create site extent dataframe for zoom line connections
site_df = data.frame(
    xmn = rep(ext(smadi_rasters[[1]])[1], length(valid_dates)),
    xmx = rep(ext(smadi_rasters[[1]])[2], length(valid_dates)),
    ymn = rep(ext(smadi_rasters[[1]])[3], length(valid_dates)),
    ymx = rep(ext(smadi_rasters[[1]])[4], length(valid_dates))
)

# Create PNG device for saving
png(output_path, width = 1600, height = 1650)

# Set up 4x4 plot layout with adjusted margins
par(family = "Arial", mfrow = c(4, length(valid_dates)), mar = c(rep(0.2, 4)), oma = c(8, 6, 0.5, 0.5))

# Row 1: Plot SMADI with zoom rectangles
for (i in 1:length(valid_dates)) {
    image(raster(smadi_rasters[[i]]),
          col = rev(spectralRamp(64)),
          range = c(common_min, common_max),
          xlab = NA, ylab = NA, xaxt='n', yaxt='n')
    
    # Add zoom rectangle and connection lines
    rect(zoom_ext[1], zoom_ext[3], zoom_ext[2], zoom_ext[4], lwd = 6)
    rect(cia_ext[1], cia_ext[3], cia_ext[2], cia_ext[4], lwd = 6)
    lines(c(site_df$xmn[i], zoom_ext[1]), c(site_df$ymn[i], zoom_ext[3]), lty=2, lwd=6)
    lines(c(site_df$xmx[i], zoom_ext[2]), c(site_df$ymn[i], zoom_ext[3]), lty=2, lwd=6)
    
    if (i == 1) mtext("dSMADI", side = 2, line = +2, cex = 3.5, adj = 0.5)
}

# Row 2: Plot zoomed SMADI
for (i in 1:length(valid_dates)) {
    image(raster(smadi_zoom_rasters[[i]]),
          col = rev(spectralRamp(64)),
          range = c(common_min, common_max),
          xlab = NA, ylab = NA, xaxt='n', yaxt='n')
    
    # Add CIA rectangle
    rect(cia_ext[1], cia_ext[3], cia_ext[2], cia_ext[4], lwd = 6, lty = 'dashed')

    if (i == 1) mtext("Zoomed", side = 2, line = +2, cex = 3.5, adj = 0.5)
}

# Row 3: Plot rESI with zoom rectangles
for (i in 1:length(valid_dates)) {
    image(raster(resi_rasters[[i]]),
          col = rev(spectralRamp(64)),
          range = c(common_min, common_max),
          xlab = NA, ylab = NA, xaxt='n', yaxt='n')
    
    # Add zoom rectangle and connection lines
    rect(zoom_ext[1], zoom_ext[3], zoom_ext[2], zoom_ext[4], lwd = 6)
    rect(cia_ext[1], cia_ext[3], cia_ext[2], cia_ext[4], lwd = 6)
    lines(c(site_df$xmn[i], zoom_ext[1]), c(site_df$ymn[i], zoom_ext[3]), lty=2, lwd=6)
    lines(c(site_df$xmx[i], zoom_ext[2]), c(site_df$ymn[i], zoom_ext[3]), lty=2, lwd=6)
    
    if (i == 1) mtext("ESI", side = 2, line = +2, cex = 3.5, adj = 0.5)
}

# Row 4: Plot zoomed rESI with date labels
for (i in 1:length(valid_dates)) {
    date_label = valid_dates_formatted[i]
    
    image(raster(resi_zoom_rasters[[i]]),
          col = rev(spectralRamp(64)),
          range = c(common_min, common_max),
          xlab = NA, ylab = NA, xaxt='n', yaxt='n')

    # Add CIA rectangle
    rect(cia_ext[1], cia_ext[3], cia_ext[2], cia_ext[4], lwd = 6, lty = 'dashed')

    # Add date labels at bottom
    mtext(date_label, side = 1, line = +4.5, cex = 3.5, adj = 0.5)
    
    if (i == 1) mtext("Zoomed", side = 2, line = +2, cex = 3.5, adj = 0.5)
}

# Close the device to save the file
dev.off()

cat(sprintf("Figure saved to: %s\n", output_path))
