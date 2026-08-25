#!/usr/bin/env Rscript
# Script: 6_esi_local_comp.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 6_esi_local_comp.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/6_esi_local_comp.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   ECOSTRESS ESI data compositing (weekly and monthly)
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-07-07
# description: Composite daily ESI data to weekly and monthly
##################################################################

# Load required libraries
library(terra)
library(lubridate)
library(dplyr)
library(foreach)
library(doParallel)

# Parallel computing
cl = makeCluster(12)
registerDoParallel(cl)

# Set directories
sites_file = "/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv"  # Sites CSV file
input_dir  = "/datasets/work/d61-af-soilmoisture/work/agri_drought/6_processed_esi"  # Input directory - modify as needed

output_dir_weekly  = "/datasets/work/d61-af-soilmoisture/work/agri_drought/7_esi_local/weekly"  # Weekly output directory
output_dir_monthly = "/datasets/work/d61-af-soilmoisture/work/agri_drought/7_esi_local/monthly"  # Monthly output directory

# Function to create empty raster based on reference
create_empty_raster = function(reference_file) {
    if (file.exists(reference_file)) {
        ref_raster = rast(reference_file)
        empty_raster = ref_raster
        values(empty_raster) = NA
        return(empty_raster)
    }
    return(NULL)
}

# Function to find daily files for a date range
find_daily_files = function(site_input_dir, start_date, end_date) {
    date_seq = seq(from = start_date, to = end_date, by = "day")
    files = c()
    
    for (date in date_seq) {
        target_date = as.Date(date, origin = "1970-01-01")
        date_str = format(target_date, "%Y%m%d")
        filename = file.path(site_input_dir, paste0("ECOSTRESS_ESI_daily_", date_str, ".tif"))
        
        if (file.exists(filename)) {
            files = c(files, filename)
        }
    }
    
    return(files)
}

# Function to composite rasters (quantile function)
composite_rasters = function(file_list, min_files = 1) {
    if (length(file_list) < min_files) {
        return(NULL)
    }
    
    tryCatch({
        raster_list = list()
        
        for (i in seq_along(file_list)) {
            raster_list[[i]] = rast(file_list[i])
        }
        
        if (length(raster_list) == 1) {
            return(raster_list[[1]])
        } else {
            # Create SpatRasterCollection and apply median quantile (50%) function
            rast_collection = rast(raster_list)
            composite_raster = app(rast_collection, fun=quantile, probs=0.50, na.rm=TRUE)
            return(composite_raster)
        }
        
    }, error = function(e) {
        cat("    Error in compositing:", e$message, "\n")
        return(NULL)
    })
}

# Function to process weekly composites for a site
process_weekly_composites = function(site_info, input_dir, output_dir, start_date, end_date, min_files = 1) {
    sitename = site_info$sitename
    
    cat("Processing weekly composites for site:", sitename, "\n")
    
    site_input_dir = file.path(input_dir, sitename)
    site_output_dir = file.path(output_dir, sitename)
    
    if (!dir.exists(site_input_dir)) {
        cat("  Input directory not found:", site_input_dir, "\n")
        return(0)
    }
    
    # Create output directory for site
    if (!dir.exists(site_output_dir)) {
        dir.create(site_output_dir, recursive = TRUE)
    }
    
    # Create weekly date sequence starting from start_date
    weekly_dates = seq(from = start_date, to = end_date, by = "week")
    
    processed_count = 0
    reference_file = NULL
    
    # Find a reference file for creating empty rasters
    all_files = list.files(site_input_dir, pattern = "ECOSTRESS_ESI_daily_.*\\.tif$", full.names = TRUE)
    if (length(all_files) > 0) {
        reference_file = all_files[1]
    }
    
    for (week_start in weekly_dates) {
        week_start_date = as.Date(week_start, origin = "1970-01-01")
        week_end_date = week_start_date + 6
        
        # Don't process beyond end_date
        if (week_start_date > end_date) {
            break
        }
        
        # Adjust week_end_date if it exceeds end_date
        if (week_end_date > end_date) {
            week_end_date = end_date
        }
        
        # Find daily files for this week
        weekly_files = find_daily_files(site_input_dir, week_start_date, week_end_date)
        
        # Create output filename
        date_str = format(week_start_date, "%Y%m%d")
        output_filename = file.path(site_output_dir, paste0("ECOSTRESS_ESI_weekly_", date_str, ".tif"))
        
        if (length(weekly_files) >= min_files) {
            # Composite the files
            composite_raster = composite_rasters(weekly_files, min_files)
            
            if (!is.null(composite_raster)) {
                writeRaster(composite_raster, output_filename, overwrite = TRUE)
                processed_count = processed_count + 1
            } else {
                # Create empty raster if compositing failed
                if (!is.null(reference_file)) {
                    empty_raster = create_empty_raster(reference_file)
                    if (!is.null(empty_raster)) {
                        writeRaster(empty_raster, output_filename, overwrite = TRUE)
                    }
                }
            }
        } else {
            # Create empty raster for insufficient data
            if (!is.null(reference_file)) {
                empty_raster = create_empty_raster(reference_file)
                if (!is.null(empty_raster)) {
                    writeRaster(empty_raster, output_filename, overwrite = TRUE)
                }
            }
        }
        
        if (processed_count %% 10 == 0 && processed_count > 0) {
            cat("  Processed", processed_count, "weeks for", sitename, "\n")
        }
    }
    
    cat("  Completed weekly processing for", sitename, "- Processed", processed_count, "weeks\n")
    return(processed_count)
}

# Function to process monthly composites for a site
process_monthly_composites = function(site_info, input_dir, output_dir, start_date, end_date, min_files = 1) {
    sitename = site_info$sitename
    
    cat("Processing monthly composites for site:", sitename, "\n")
    
    site_input_dir = file.path(input_dir, sitename)
    site_output_dir = file.path(output_dir, sitename)
    
    if (!dir.exists(site_input_dir)) {
        cat("  Input directory not found:", site_input_dir, "\n")
        return(0)
    }
    
    # Create output directory for site
    if (!dir.exists(site_output_dir)) {
        dir.create(site_output_dir, recursive = TRUE)
    }
    
    # Create monthly date sequence - much simpler approach!
    monthly_dates = seq(from = start_date, to = end_date, by = "month")
    
    processed_count = 0
    reference_file = NULL
    
    # Find a reference file for creating empty rasters
    all_files = list.files(site_input_dir, pattern = "ECOSTRESS_ESI_daily_.*\\.tif$", full.names = TRUE)
    if (length(all_files) > 0) {
        reference_file = all_files[1]
    }
    
    for (month_start in monthly_dates) {
        month_start_date = as.Date(month_start, origin = "1970-01-01")
        
        # Calculate month end date using lubridate
        month_end_date = ceiling_date(month_start_date, "month") - days(1)
        
        # Don't process beyond end_date
        if (month_start_date > end_date) {
            break
        }
        
        # Adjust month_end_date if it exceeds end_date
        if (month_end_date > end_date) {
            month_end_date = end_date
        }
        
        # Find daily files for this month
        monthly_files = find_daily_files(site_input_dir, month_start_date, month_end_date)
        
        # Create output filename
        date_str = format(month_start_date, "%Y%m")
        output_filename = file.path(site_output_dir, paste0("ECOSTRESS_ESI_monthly_", date_str, ".tif"))
        
        if (length(monthly_files) >= min_files) {
            # Composite the files
            composite_raster = composite_rasters(monthly_files, min_files)
            
            if (!is.null(composite_raster)) {
                writeRaster(composite_raster, output_filename, overwrite = TRUE)
                processed_count = processed_count + 1
            } else {
                # Create empty raster if compositing failed
                if (!is.null(reference_file)) {
                    empty_raster = create_empty_raster(reference_file)
                    if (!is.null(empty_raster)) {
                        writeRaster(empty_raster, output_filename, overwrite = TRUE)
                    }
                }
            }
        } else {
            # Create empty raster for insufficient data
            if (!is.null(reference_file)) {
                empty_raster = create_empty_raster(reference_file)
                if (!is.null(empty_raster)) {
                    writeRaster(empty_raster, output_filename, overwrite = TRUE)
                }
            }
        }
        
        if (processed_count %% 10 == 0 && processed_count > 0) {
            cat("  Processed", processed_count, "months for", sitename, "\n")
        }
    }
    
    cat("  Completed monthly processing for", sitename, "- Processed", processed_count, "months\n")
    return(processed_count)
}

# Main processing function
main_compositing = function() {
    
    # Create output directories
    if (!dir.exists(output_dir_weekly)) {
        dir.create(output_dir_weekly, recursive = TRUE)
    }
    
    if (!dir.exists(output_dir_monthly)) {
        dir.create(output_dir_monthly, recursive = TRUE)
    }
    
    # Read study sites
    if (!file.exists(sites_file)) {
        stop("Study sites file not found: ", sites_file)
    }
    
    sites_data = read.csv(sites_file)
    
    # Define date range
    start_date = as.Date("2016-01-01")
    end_date = as.Date("2023-12-31")
    
    # Minimum files required for compositing (set to 1 to be lenient)
    min_files = 2
    
    cat("Starting ECOSTRESS ESI compositing\n")
    cat("Date range:", format(start_date), "to", format(end_date), "\n")
    cat("Minimum files for compositing:", min_files, "\n")
    cat("Number of sites:", nrow(sites_data), "\n\n")
    
    # Process weekly composites
    cat("=== PROCESSING WEEKLY COMPOSITES ===\n")
    
    foreach (i = 1:nrow(sites_data), 
            .packages = c('terra', 'lubridate', 'dplyr'),
            .export = c('process_weekly_composites', 'find_daily_files', 'composite_rasters', 
                        'create_empty_raster', 'input_dir', 'output_dir_weekly', 
                        'start_date', 'end_date', 'min_files')) %dopar% {
        
        site_info = sites_data[i, ]
        process_weekly_composites(site_info, input_dir, output_dir_weekly, start_date, end_date, min_files)
    }
    
    cat("\n=== PROCESSING MONTHLY COMPOSITES ===\n")
    
    # Process monthly composites
    foreach (i = 1:nrow(sites_data), 
            .packages = c('terra', 'lubridate', 'dplyr'),
            .export = c('process_monthly_composites', 'find_daily_files', 'composite_rasters', 
                        'create_empty_raster', 'input_dir', 'output_dir_monthly', 
                        'start_date', 'end_date', 'min_files')) %dopar% {
        
        site_info = sites_data[i, ]
        process_monthly_composites(site_info, input_dir, output_dir_monthly, start_date, end_date, min_files)
    }
    
    cat("\nCompositing completed!\n")
    cat("Weekly output directory:", output_dir_weekly, "\n")
    cat("Monthly output directory:", output_dir_monthly, "\n")
}

# Run the main compositing
main_compositing()
