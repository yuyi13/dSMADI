#!/usr/bin/env Rscript
# Script: 7_crosscor_spatial_esi.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 7_crosscor_spatial_esi.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/7_crosscor_spatial_esi.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   SMADI-ESI spatial cross-correlation by distance lag, stratified by cropland classes
# author:      Modified for spatial cross-correlation analysis
# last update: 2025-07-22
# approach:    Calculate spatial cross-correlation between SMADI and rESI at different distance lags,
#              stratified by irrigation/cropland classes (non-crop, irrigated, rainfed)
# output:      CSV time series of cross-correlation values for each distance lag, site and class
##################################################################

# Load required libraries
library(terra)      # Modern raster analysis
library(sf)         # Spatial features
library(dplyr)      # Data manipulation
library(tidyr)      # Data reshaping

# Function to check valid pixel percentage in ESI imagery (reused from original)
check_esi_validity = function(esi_file, min_valid_percent = 66) {
    tryCatch({
        esi_raster = rast(esi_file)
        total_cells = ncell(esi_raster)
        valid_cells = sum(!is.na(values(esi_raster, na.rm = FALSE)))
        valid_percent = (valid_cells / total_cells) * 100
        
        return(list(
            valid = valid_percent >= min_valid_percent,
            valid_percent = valid_percent,
            total_cells = total_cells,
            valid_cells = valid_cells
        ))
    }, error = function(e) {
        warning(sprintf("Error checking ESI validity for %s: %s", basename(esi_file), e$message))
        return(list(valid = FALSE, valid_percent = 0, total_cells = 0, valid_cells = 0))
    })
}

# Function to crop irrigation map to site extent
crop_irrigation_to_site = function(irrigation_path, template_raster) {
    cat("    Cropping irrigation map to site extent...\n")
    
    irrigation_full = rast(irrigation_path)
    site_extent = ext(template_raster)
    irrigation_cropped = crop(irrigation_full, site_extent)
    irrigation_resampled = resample(irrigation_cropped, template_raster, method = "near")
    
    return(irrigation_resampled)
}

# Function to calculate spatial cross-correlation for a given date, irrigation class, and distance lag
calculate_spatial_crosscorrelation_by_class = function(smadi_raster, esi_raster, irrigation_raster, 
                                                     irrigation_class, distance_lags, 
                                                     max_pairs_per_lag = 5000, min_pairs = 30) {
    
    # Create mask for this irrigation class
    class_mask = irrigation_raster == irrigation_class
    
    # Get coordinates and values for pixels in this class
    coords = as.data.frame(xyFromCell(smadi_raster, which(values(class_mask) & !is.na(values(class_mask)))))
    smadi_values = values(smadi_raster)[which(values(class_mask) & !is.na(values(class_mask)))]
    esi_values = values(esi_raster)[which(values(class_mask) & !is.na(values(class_mask)))]
    
    # Remove pixels with NA values in either dataset
    valid_idx = !is.na(smadi_values) & !is.na(esi_values)
    coords_clean = coords[valid_idx, ]
    smadi_clean = smadi_values[valid_idx]
    esi_clean = esi_values[valid_idx]
    
    if (nrow(coords_clean) < min_pairs) {
        # Return empty results for all lags if insufficient data
        return(data.frame(
            distance_lag_km = distance_lags,
            n_pairs = 0,
            pearson_correlation = NA,
            pearson_pvalue = NA,
            spearman_correlation = NA,
            spearman_pvalue = NA,
            mean_distance_km = NA,
            sd_distance_km = NA
        ))
    }
    
    # Calculate distance matrix (this can be memory intensive for large datasets)
    cat(sprintf("      Calculating distances for %d pixels...\n", nrow(coords_clean)))
    
    # Sample pixels if too many to avoid memory issues
    if (nrow(coords_clean) > 1000) {  # More aggressive sampling
        sample_size = min(1000, nrow(coords_clean))  # Cap at 1000 pixels
        sample_idx = sample(1:nrow(coords_clean), sample_size)
        coords_sample = coords_clean[sample_idx, ]
        smadi_sample = smadi_clean[sample_idx]
        esi_sample = esi_clean[sample_idx]
        cat(sprintf("      Sampled %d pixels from %d total pixels for memory efficiency...\n", sample_size, nrow(coords_clean)))
    } else {
        coords_sample = coords_clean
        smadi_sample = smadi_clean
        esi_sample = esi_clean
    }
    
    # Check if we have valid coordinates after sampling
    if (nrow(coords_sample) < 2) {
        cat(sprintf("      WARNING: Insufficient coordinates after sampling (%d pixels)\n", nrow(coords_sample)))
        return(data.frame(
            distance_lag_km = distance_lags,
            n_pairs = 0,
            pearson_correlation = NA,
            pearson_pvalue = NA,
            spearman_correlation = NA,
            spearman_pvalue = NA,
            mean_distance_km = NA,
            sd_distance_km = NA
        ))
    }
    
    # Convert coordinates to spatial points for distance calculation
    tryCatch({
        # Get CRS from raster
        raster_crs = st_crs(smadi_raster)
        if (is.na(raster_crs)) {
            # If no CRS, assume projected coordinates (use a generic projected CRS)
            coords_sf_sample = st_as_sf(coords_sample, coords = c("x", "y"), crs = 3857)  # Web Mercator
        } else {
            coords_sf_sample = st_as_sf(coords_sample, coords = c("x", "y"), crs = raster_crs)
        }
        
        # Calculate pairwise distances (convert from meters to km)
        dist_matrix_raw = st_distance(coords_sf_sample)
        dist_matrix = as.numeric(dist_matrix_raw) / 1000
        
        # Reshape into matrix form
        n_points = nrow(coords_sample)
        dist_matrix = matrix(dist_matrix, nrow = n_points, ncol = n_points)
        
        cat(sprintf("      Distance matrix: %dx%d, range: %.3f - %.3f km\n", 
                   nrow(dist_matrix), ncol(dist_matrix), min(dist_matrix), max(dist_matrix)))
        
    }, error = function(e) {
        cat(sprintf("      ERROR in distance calculation: %s\n", e$message))
        cat(sprintf("      Falling back to Euclidean distance in coordinate space...\n"))
        
        # Fallback: calculate Euclidean distances in coordinate space
        x_coords = coords_sample$x
        y_coords = coords_sample$y
        
        # Create distance matrix manually
        n_points = length(x_coords)
        dist_matrix = matrix(0, nrow = n_points, ncol = n_points)
        
        for (i in 1:n_points) {
            for (j in 1:n_points) {
                # Calculate Euclidean distance and convert to km (assuming coordinates are in meters)
                dist_matrix[i, j] = sqrt((x_coords[i] - x_coords[j])^2 + (y_coords[i] - y_coords[j])^2) / 1000
            }
        }
        
        cat(sprintf("      Fallback distance matrix: %dx%d, range: %.3f - %.3f km\n", 
                   nrow(dist_matrix), ncol(dist_matrix), min(dist_matrix), max(dist_matrix)))
    })
    
    # Initialize results for each distance lag
    lag_results = data.frame()
    
    for (lag_km in distance_lags) {
        cat(sprintf("        Processing lag %g km...\n", lag_km))
        
        # Define distance range for this lag (±25% tolerance)
        if (lag_km == 0) {
            # For lag 0, use very small distance (same pixel or immediate neighbors)
            lower_bound = 0
            upper_bound = 0.1  # 100m tolerance
        } else {
            tolerance = lag_km * 0.25  # 25% tolerance
            lower_bound = lag_km - tolerance
            upper_bound = lag_km + tolerance
        }
        
        cat(sprintf("          Distance range: %.3f - %.3f km\n", lower_bound, upper_bound))
        
        # Find pixel pairs within this distance range
        pair_mask = dist_matrix >= lower_bound & dist_matrix <= upper_bound
        pair_indices = which(pair_mask, arr.ind = TRUE)
        
        cat(sprintf("          Found %d potential pairs\n", nrow(pair_indices)))
        
        # Remove diagonal (same pixel pairs) for non-zero lags
        if (lag_km > 0 && nrow(pair_indices) > 0) {
            diagonal_mask = pair_indices[,1] != pair_indices[,2]
            pair_indices = pair_indices[diagonal_mask, , drop = FALSE]
            cat(sprintf("          After removing diagonal: %d pairs\n", nrow(pair_indices)))
        }
        
        if (nrow(pair_indices) < min_pairs) {
            # Insufficient pairs for this lag
            cat(sprintf("          Insufficient pairs (%d < %d required)\n", nrow(pair_indices), min_pairs))
            lag_result = data.frame(
                distance_lag_km = lag_km,
                n_pairs = nrow(pair_indices),
                pearson_correlation = NA,
                pearson_pvalue = NA,
                spearman_correlation = NA,
                spearman_pvalue = NA,
                mean_distance_km = ifelse(nrow(pair_indices) > 0, mean(dist_matrix[pair_indices]), NA),
                sd_distance_km = ifelse(nrow(pair_indices) > 0, sd(dist_matrix[pair_indices]), NA)
            )
        } else {
            # Sample pairs if too many to avoid computational burden
            if (nrow(pair_indices) > max_pairs_per_lag) {
                sample_pair_idx = sample(1:nrow(pair_indices), max_pairs_per_lag)
                pair_indices = pair_indices[sample_pair_idx, , drop = FALSE]
                cat(sprintf("          Sampled down to %d pairs\n", nrow(pair_indices)))
            }
            
            # Extract values for pairs
            smadi_pairs = smadi_sample[pair_indices[,1]]
            esi_pairs = esi_sample[pair_indices[,2]]
            actual_distances = dist_matrix[pair_indices]
            
            cat(sprintf("          Calculating correlations for %d pairs...\n", length(smadi_pairs)))
            
            # Calculate correlations for this lag
            pearson_test = tryCatch({
                cor.test(smadi_pairs, esi_pairs, method = "pearson")
            }, error = function(e) {
                cat(sprintf("            Pearson correlation failed: %s\n", e$message))
                list(estimate = NA, p.value = NA)
            })
            
            spearman_test = tryCatch({
                cor.test(smadi_pairs, esi_pairs, method = "spearman")
            }, error = function(e) {
                cat(sprintf("            Spearman correlation failed: %s\n", e$message))
                list(estimate = NA, p.value = NA)
            })
            
            lag_result = data.frame(
                distance_lag_km = lag_km,
                n_pairs = nrow(pair_indices),
                pearson_correlation = as.numeric(pearson_test$estimate),
                pearson_pvalue = pearson_test$p.value,
                spearman_correlation = as.numeric(spearman_test$estimate),
                spearman_pvalue = spearman_test$p.value,
                mean_distance_km = mean(actual_distances),
                sd_distance_km = sd(actual_distances)
            )
            
            cat(sprintf("          Results: Pearson=%.3f, Spearman=%.3f\n", 
                       lag_result$pearson_correlation, lag_result$spearman_correlation))
        }
        
        lag_results = rbind(lag_results, lag_result)
    }
    
    return(lag_results)
}

# Main function for spatial cross-correlation analysis
smadi_esi_spatial_crosscorrelation_analysis = function(smadi_dir, esi_dir, irrigation_path, 
                                                      output_dir, site_name,
                                                      year_start = 2016, year_end = 2023, 
                                                      min_valid_percent = 66, min_pairs = 30,
                                                      distance_lags = c(0, 0.5, 1, 2, 3, 5, 7, 10, 15, 20),
                                                      max_pairs_per_lag = 5000) {
    
    cat(sprintf("\n=== Processing spatial cross-correlation for site: %s ===\n", site_name))
    
    # Create output directory
    if (!dir.exists(output_dir)) {
        dir.create(output_dir, recursive = TRUE)
    }
    
    # 1. LOAD AND FILTER DATA (similar to original script)
    smadi_files = list.files(smadi_dir, pattern = ".nc", full.names = TRUE)
    esi_files = list.files(esi_dir, pattern = ".tif", full.names = TRUE)
    
    if (length(smadi_files) == 0) {
        warning(sprintf("No SMADI files found in: %s", smadi_dir))
        return(NULL)
    }
    
    if (length(esi_files) == 0) {
        warning(sprintf("No ESI files found in: %s", esi_dir))
        return(NULL)
    }
    
    # Extract dates
    smadi_dates = as.Date(regmatches(basename(smadi_files), regexpr("\\d{8}", basename(smadi_files))), format = "%Y%m%d")
    esi_dates = as.Date(regmatches(basename(esi_files), regexpr("\\d{8}", basename(esi_files))), format = "%Y%m%d")
    
    # Filter by year range
    smadi_in_range = smadi_dates >= as.Date(paste0(year_start, "-01-01")) & 
                     smadi_dates <= as.Date(paste0(year_end, "-12-31"))
    esi_in_range = esi_dates >= as.Date(paste0(year_start, "-01-01")) & 
                   esi_dates <= as.Date(paste0(year_end, "-12-31"))
    
    smadi_files_filtered = smadi_files[smadi_in_range]
    smadi_dates_filtered = smadi_dates[smadi_in_range]
    esi_files_filtered = esi_files[esi_in_range]
    esi_dates_filtered = esi_dates[esi_in_range]
    
    cat(sprintf("ESI files in date range: %d\n", length(esi_files_filtered)))
    
    # 2. FILTER ESI FILES BY VALID PIXEL PERCENTAGE
    cat(sprintf("Filtering ESI files by valid pixel threshold (>= %d%%)...\n", min_valid_percent))
    
    valid_esi_files = character()
    valid_esi_dates = as.Date(character())
    esi_validity_results = list()
    
    for (i in seq_along(esi_files_filtered)) {
        esi_file = esi_files_filtered[i]
        esi_date = esi_dates_filtered[i]
        
        validity = check_esi_validity(esi_file, min_valid_percent)
        
        esi_validity_results[[as.character(esi_date)]] = list(
            date = esi_date,
            file = basename(esi_file),
            valid_percent = validity$valid_percent,
            total_cells = validity$total_cells,
            valid_cells = validity$valid_cells,
            passes_threshold = validity$valid
        )
        
        if (validity$valid) {
            valid_esi_files = c(valid_esi_files, esi_file)
            valid_esi_dates = c(valid_esi_dates, esi_date)
        }
    }
    
    cat(sprintf("ESI files passing validity threshold: %d/%d (%.1f%%)\n", 
                length(valid_esi_files), length(esi_files_filtered),
                100 * length(valid_esi_files) / length(esi_files_filtered)))
    
    # 3. MATCH VALID ESI WITH SMADI FILES
    matched_files = data.frame()
    for (i in seq_along(valid_esi_dates)) {
        date = valid_esi_dates[i]
        esi_file = valid_esi_files[i]
        smadi_file = smadi_files_filtered[smadi_dates_filtered == date]
        
        if (length(smadi_file) == 1) {
            matched_files = rbind(matched_files, data.frame(
                date = date,
                smadi_file = smadi_file,
                esi_file = esi_file,
                stringsAsFactors = FALSE
            ))
        }
    }
    
    if (nrow(matched_files) == 0) {
        warning(sprintf("No matching SMADI-ESI pairs found for site: %s", site_name))
        return(NULL)
    }
    
    cat(sprintf("Found %d matching SMADI-ESI pairs\n", nrow(matched_files)))
    
    # 4. LOAD IRRIGATION MAP
    cat("Loading irrigation map...\n")
    # Load a sample raster to get the template for cropping irrigation
    sample_raster = rast(matched_files$esi_file[1])
    irrigation_map = crop_irrigation_to_site(irrigation_path, sample_raster)
    
    # Get unique irrigation classes (excluding 0 = nodata)
    irrigation_classes = unique(values(irrigation_map, na.rm = TRUE))
    irrigation_classes = irrigation_classes[!is.na(irrigation_classes) & irrigation_classes != 0]
    
    if (length(irrigation_classes) == 0) {
        warning(sprintf("No valid irrigation classes found for site: %s", site_name))
        return(NULL)
    }
    
    # Define class labels
    class_labels = c("1" = "non_crop", "2" = "irrigated", "3" = "rainfed")
    
    cat(sprintf("Site has irrigation classes: %s\n", paste(irrigation_classes, collapse = ", ")))
    cat(sprintf("Distance lags (km): %s\n", paste(distance_lags, collapse = ", ")))
    
    # 5. CALCULATE SPATIAL CROSS-CORRELATIONS FOR EACH DATE AND CLASS
    cat("\n=== Calculating spatial cross-correlations by date and irrigation class ===\n")
    
    # Initialize results data frame
    spatial_crosscorrelations = data.frame()
    
    # Process each matched date
    for (i in 1:nrow(matched_files)) {
        date = matched_files$date[i]
        smadi_file = matched_files$smadi_file[i]
        esi_file = matched_files$esi_file[i]
        
        cat(sprintf("Processing date %d/%d: %s\n", i, nrow(matched_files), date))
        
        tryCatch({
            # Load rasters for this date
            smadi_raster = rast(smadi_file)
            esi_raster = rast(esi_file)
            resi_raster = 1 - esi_raster  # Reverse ESI
            
            # Resample to ensure same extent/resolution
            resi_resampled = resample(resi_raster, smadi_raster, method = "bilinear")
            irrigation_resampled = resample(irrigation_map, smadi_raster, method = "near")
            
            # Calculate cross-correlations for each irrigation class
            for (irr_class in irrigation_classes) {
                class_label = class_labels[as.character(irr_class)]
                
                cat(sprintf("  Processing class %d (%s)...\n", irr_class, class_label))
                
                # Calculate spatial cross-correlation for this class and date
                crosscorrelation_results = calculate_spatial_crosscorrelation_by_class(
                    smadi_raster = smadi_raster,
                    esi_raster = resi_resampled,
                    irrigation_raster = irrigation_resampled,
                    irrigation_class = irr_class,
                    distance_lags = distance_lags,
                    max_pairs_per_lag = max_pairs_per_lag,
                    min_pairs = min_pairs
                )
                
                # Add metadata to results
                crosscorrelation_results$site_name = site_name
                crosscorrelation_results$date = date
                crosscorrelation_results$year = as.numeric(format(date, "%Y"))
                crosscorrelation_results$month = as.numeric(format(date, "%m"))
                crosscorrelation_results$day = as.numeric(format(date, "%d"))
                crosscorrelation_results$doy = as.numeric(format(date, "%j"))  # Day of year
                crosscorrelation_results$irrigation_class = irr_class
                crosscorrelation_results$class_label = class_label
                crosscorrelation_results$smadi_file = basename(smadi_file)
                crosscorrelation_results$esi_file = basename(esi_file)
                
                # Reorder columns
                crosscorrelation_results = crosscorrelation_results[, c("site_name", "date", "year", "month", "day", "doy",
                                                                       "irrigation_class", "class_label", "distance_lag_km",
                                                                       "n_pairs", "pearson_correlation", "pearson_pvalue",
                                                                       "spearman_correlation", "spearman_pvalue",
                                                                       "mean_distance_km", "sd_distance_km",
                                                                       "smadi_file", "esi_file")]
                
                spatial_crosscorrelations = rbind(spatial_crosscorrelations, crosscorrelation_results)
            }
            
            # Also calculate overall cross-correlation (all classes combined)
            cat("  Processing all classes combined...\n")
            
            # Create mask for valid irrigation data (any class except 0)
            valid_irrigation_mask = irrigation_resampled %in% irrigation_classes
            
            # Calculate overall spatial cross-correlation
            overall_crosscorrelation = calculate_spatial_crosscorrelation_by_class(
                smadi_raster = smadi_raster,
                esi_raster = resi_resampled,
                irrigation_raster = valid_irrigation_mask,  # Use as binary mask
                irrigation_class = 1,  # Binary mask, so use 1
                distance_lags = distance_lags,
                max_pairs_per_lag = max_pairs_per_lag,
                min_pairs = min_pairs
            )
            
            # Add metadata for overall results
            overall_crosscorrelation$site_name = site_name
            overall_crosscorrelation$date = date
            overall_crosscorrelation$year = as.numeric(format(date, "%Y"))
            overall_crosscorrelation$month = as.numeric(format(date, "%m"))
            overall_crosscorrelation$day = as.numeric(format(date, "%d"))
            overall_crosscorrelation$doy = as.numeric(format(date, "%j"))
            overall_crosscorrelation$irrigation_class = 999  # Use 999 for "all classes"
            overall_crosscorrelation$class_label = "all_classes"
            overall_crosscorrelation$smadi_file = basename(smadi_file)
            overall_crosscorrelation$esi_file = basename(esi_file)
            
            # Reorder columns
            overall_crosscorrelation = overall_crosscorrelation[, c("site_name", "date", "year", "month", "day", "doy",
                                                                   "irrigation_class", "class_label", "distance_lag_km",
                                                                   "n_pairs", "pearson_correlation", "pearson_pvalue",
                                                                   "spearman_correlation", "spearman_pvalue",
                                                                   "mean_distance_km", "sd_distance_km",
                                                                   "smadi_file", "esi_file")]
            
            spatial_crosscorrelations = rbind(spatial_crosscorrelations, overall_crosscorrelation)
            
        }, error = function(e) {
            cat(sprintf("    Error processing date %s: %s\n", date, e$message))
        })
    }
    
    # 6. SAVE RESULTS
    cat("Saving spatial cross-correlation results...\n")
    
    # Save detailed time series
    write.csv(spatial_crosscorrelations, file.path(output_dir, "spatial_crosscorrelations_by_date_and_class.csv"), row.names = FALSE)
    
    # Create summary statistics
    if (nrow(spatial_crosscorrelations) > 0) {
        # Summary by irrigation class and distance lag
        class_lag_summary = spatial_crosscorrelations %>%
            group_by(site_name, irrigation_class, class_label, distance_lag_km) %>%
            summarise(
                n_dates = n(),
                mean_pearson_correlation = mean(pearson_correlation, na.rm = TRUE),
                median_pearson_correlation = median(pearson_correlation, na.rm = TRUE),
                sd_pearson_correlation = sd(pearson_correlation, na.rm = TRUE),
                mean_spearman_correlation = mean(spearman_correlation, na.rm = TRUE),
                median_spearman_correlation = median(spearman_correlation, na.rm = TRUE),
                sd_spearman_correlation = sd(spearman_correlation, na.rm = TRUE),
                mean_n_pairs = mean(n_pairs, na.rm = TRUE),
                significant_pearson_dates = sum(pearson_pvalue < 0.05, na.rm = TRUE),
                significant_spearman_dates = sum(spearman_pvalue < 0.05, na.rm = TRUE),
                .groups = 'drop'
            )
        
        write.csv(class_lag_summary, file.path(output_dir, "spatial_crosscorrelation_summary_by_class_and_lag.csv"), row.names = FALSE)
        
        # Create correlogram format (wide format with lags as columns) for easier plotting
        correlogram_pearson = spatial_crosscorrelations %>%
            select(site_name, date, year, month, day, doy, class_label, distance_lag_km, pearson_correlation) %>%
            pivot_wider(
                names_from = distance_lag_km,
                values_from = pearson_correlation,
                names_prefix = "lag_",
                names_sep = "_km"
            )
        
        correlogram_spearman = spatial_crosscorrelations %>%
            select(site_name, date, year, month, day, doy, class_label, distance_lag_km, spearman_correlation) %>%
            pivot_wider(
                names_from = distance_lag_km,
                values_from = spearman_correlation,
                names_prefix = "lag_",
                names_sep = "_km"
            )
        
        write.csv(correlogram_pearson, file.path(output_dir, "correlogram_pearson_wide_format.csv"), row.names = FALSE)
        write.csv(correlogram_spearman, file.path(output_dir, "correlogram_spearman_wide_format.csv"), row.names = FALSE)
    }
    
    # Save ESI validity summary (same as original)
    esi_summary = do.call(rbind, lapply(esi_validity_results, function(x) {
        data.frame(
            site_name = site_name,
            date = x$date,
            esi_file = x$file,
            valid_percent = round(x$valid_percent, 2),
            total_cells = x$total_cells,
            valid_cells = x$valid_cells,
            passes_threshold = x$passes_threshold,
            included_in_analysis = x$date %in% matched_files$date,
            stringsAsFactors = FALSE
        )
    }))
    
    write.csv(esi_summary, file.path(output_dir, "esi_validity_summary.csv"), row.names = FALSE)
    
    # Save irrigation map for this site
    writeRaster(irrigation_map, file.path(output_dir, "irrigation_clipped.tif"), overwrite = TRUE)
    
    cat(sprintf("Spatial cross-correlation analysis complete for %s! Results saved to: %s\n", site_name, output_dir))
    
    return(list(
        site_name = site_name,
        spatial_crosscorrelations = spatial_crosscorrelations,
        class_lag_summary = class_lag_summary,
        esi_validity_summary = esi_summary,
        n_dates_processed = nrow(matched_files),
        n_irrigation_classes = length(irrigation_classes),
        irrigation_classes = irrigation_classes,
        distance_lags = distance_lags,
        analysis_successful = TRUE
    ))
}

# MAIN EXECUTION - MULTI-SITE SPATIAL CROSS-CORRELATION ANALYSIS
cat("=== MULTI-SITE SMADI-ESI SPATIAL CROSS-CORRELATION ANALYSIS BY CROPLAND CLASS ===\n")

# Read study sites CSV file
sites_csv = "/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv"
if (!file.exists(sites_csv)) {
    stop("Study sites CSV file not found. Please check the file path.")
}

sites_data = read.csv(sites_csv, stringsAsFactors = FALSE)
cat(sprintf("Found %d study sites\n", nrow(sites_data)))

# Base directories
BASE_SMADI_DIR = "/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_local_100m/S-GRAFS/weekly/ubestarfm"
BASE_ESI_DIR = "/datasets/work/d61-af-soilmoisture/work/agri_drought/7_esi_local/weekly"
IRRIGATION_PATH = "/datasets/work/d61-af-soilmoisture/work/agri_drought/irrigation_area/USGS_GFSAD_croplands_30m.tiff"
BASE_OUTPUT_DIR = "/datasets/work/d61-af-soilmoisture/work/agri_drought/8_cropland_spatial_crosscor"

# Check if irrigation map exists
if (!file.exists(IRRIGATION_PATH)) {
    stop(sprintf("Irrigation map not found: %s", IRRIGATION_PATH))
}

# Analysis parameters
DISTANCE_LAGS = c(0, 0.5, 1, 2, 3, 5, 7, 10, 15, 20)  # Distance lags in km
MAX_PAIRS_PER_LAG = 5000  # Maximum number of pixel pairs per lag to avoid memory issues
MIN_PAIRS = 30  # Minimum number of pairs required for correlation calculation

cat(sprintf("Distance lags (km): %s\n", paste(DISTANCE_LAGS, collapse = ", ")))
cat(sprintf("Max pairs per lag: %d\n", MAX_PAIRS_PER_LAG))
cat(sprintf("Min pairs required: %d\n", MIN_PAIRS))

# Initialize results tracking
all_results = list()
successful_sites = character()
failed_sites = character()
all_spatial_crosscorrelations = list()

# Create base output directory
if (!dir.exists(BASE_OUTPUT_DIR)) {
    dir.create(BASE_OUTPUT_DIR, recursive = TRUE)
}

# Process each site
for (i in 1:nrow(sites_data)) {
    site_name = sites_data$sitename[i]
    
    # Construct directories for this site
    smadi_dir = file.path(BASE_SMADI_DIR, site_name)
    esi_dir = file.path(BASE_ESI_DIR, site_name)
    output_dir = file.path(BASE_OUTPUT_DIR, site_name)
    
    cat(sprintf("\n--- Processing site %d/%d: %s ---\n", i, nrow(sites_data), site_name))
    cat(sprintf("SMADI dir: %s\n", smadi_dir))
    cat(sprintf("ESI dir: %s\n", esi_dir))
    cat(sprintf("Output dir: %s\n", output_dir))
    
    # Check if directories exist
    if (!dir.exists(smadi_dir)) {
        cat(sprintf("WARNING: SMADI directory not found for %s: %s\n", site_name, smadi_dir))
        failed_sites = c(failed_sites, site_name)
        next
    }
    
    if (!dir.exists(esi_dir)) {
        cat(sprintf("WARNING: ESI directory not found for %s: %s\n", site_name, esi_dir))
        failed_sites = c(failed_sites, site_name)
        next
    }
    
    # Run analysis for this site
    tryCatch({
        result = smadi_esi_spatial_crosscorrelation_analysis(
            smadi_dir = smadi_dir,
            esi_dir = esi_dir,
            irrigation_path = IRRIGATION_PATH,
            output_dir = output_dir,
            site_name = site_name,
            year_start = 2016,
            year_end = 2023,
            min_valid_percent = 66,  # 66% ESI valid pixel threshold
            min_pairs = MIN_PAIRS,
            distance_lags = DISTANCE_LAGS,
            max_pairs_per_lag = MAX_PAIRS_PER_LAG
        )
        
        if (!is.null(result)) {
            all_results[[site_name]] = result
            all_spatial_crosscorrelations[[site_name]] = result$spatial_crosscorrelations
            
            if (result$analysis_successful) {
                successful_sites = c(successful_sites, site_name)
                cat(sprintf("✓ SUCCESS: %s processed successfully (%d dates, %d classes, %d lags)\n", 
                           site_name, result$n_dates_processed, result$n_irrigation_classes, length(result$distance_lags)))
            } else {
                failed_sites = c(failed_sites, site_name)
                cat(sprintf("◐ PARTIAL: %s - processed but with issues\n", site_name))
            }
        } else {
            failed_sites = c(failed_sites, site_name)
            cat(sprintf("✗ FAILED: %s returned NULL result\n", site_name))
        }
        
    }, error = function(e) {
        cat(sprintf("✗ ERROR processing %s: %s\n", site_name, e$message))
        failed_sites <<- c(failed_sites, site_name)
    })
}

# COMPREHENSIVE SUMMARY REPORT
cat("\n", rep("=", 70), "\n")
cat("MULTI-SITE SPATIAL CROSS-CORRELATION ANALYSIS SUMMARY\n")
cat(rep("=", 70), "\n")

cat(sprintf("Total sites processed: %d\n", nrow(sites_data)))
cat(sprintf("Successful analyses: %d\n", length(successful_sites)))
cat(sprintf("Failed analyses: %d\n", length(failed_sites)))

# Create comprehensive summary
if (length(all_spatial_crosscorrelations) > 0) {
    cat("\n=== SPATIAL CROSS-CORRELATION SUMMARY ===\n")
    
    # Combine all spatial cross-correlations
    combined_spatial_crosscorrelations = do.call(rbind, all_spatial_crosscorrelations)
    
    # Save combined results
    write.csv(combined_spatial_crosscorrelations, file.path(BASE_OUTPUT_DIR, "all_sites_spatial_crosscorrelations_combined.csv"), row.names = FALSE)
    
    # Create site-level summary
    site_summary = combined_spatial_crosscorrelations %>%
        group_by(site_name, irrigation_class, class_label, distance_lag_km) %>%
        summarise(
            n_dates = n(),
            mean_pearson = round(mean(pearson_correlation, na.rm = TRUE), 4),
            median_pearson = round(median(pearson_correlation, na.rm = TRUE), 4),
            mean_spearman = round(mean(spearman_correlation, na.rm = TRUE), 4),
            median_spearman = round(median(spearman_correlation, na.rm = TRUE), 4),
            mean_n_pairs = round(mean(n_pairs, na.rm = TRUE), 0),
            significant_pearson_dates = sum(pearson_pvalue < 0.05, na.rm = TRUE),
            significant_spearman_dates = sum(spearman_pvalue < 0.05, na.rm = TRUE),
            .groups = 'drop'
        )
    
    write.csv(site_summary, file.path(BASE_OUTPUT_DIR, "spatial_crosscorrelation_site_summary.csv"), row.names = FALSE)
    
    # Create overall summary by irrigation class and distance lag
    overall_summary = combined_spatial_crosscorrelations %>%
        group_by(irrigation_class, class_label, distance_lag_km) %>%
        summarise(
            n_sites = n_distinct(site_name),
            total_observations = n(),
            mean_pearson = round(mean(pearson_correlation, na.rm = TRUE), 4),
            median_pearson = round(median(pearson_correlation, na.rm = TRUE), 4),
            sd_pearson = round(sd(pearson_correlation, na.rm = TRUE), 4),
            mean_spearman = round(mean(spearman_correlation, na.rm = TRUE), 4),
            median_spearman = round(median(spearman_correlation, na.rm = TRUE), 4),
            sd_spearman = round(sd(spearman_correlation, na.rm = TRUE), 4),
            mean_n_pairs = round(mean(n_pairs, na.rm = TRUE), 0),
            .groups = 'drop'
        )
    
    write.csv(overall_summary, file.path(BASE_OUTPUT_DIR, "spatial_crosscorrelation_overall_summary.csv"), row.names = FALSE)
    
    cat(sprintf("Combined spatial cross-correlation results saved to:\n"))
    cat(sprintf("- All data: %s\n", file.path(BASE_OUTPUT_DIR, "all_sites_spatial_crosscorrelations_combined.csv")))
    cat(sprintf("- Site summary: %s\n", file.path(BASE_OUTPUT_DIR, "spatial_crosscorrelation_site_summary.csv")))
    cat(sprintf("- Overall summary: %s\n", file.path(BASE_OUTPUT_DIR, "spatial_crosscorrelation_overall_summary.csv")))
    
    # Print key findings
    cat(sprintf("\nKey findings:\n"))
    cat(sprintf("- Total observations: %d\n", nrow(combined_spatial_crosscorrelations)))
    cat(sprintf("- Date range: %s to %s\n", 
                min(combined_spatial_crosscorrelations$date, na.rm = TRUE),
                max(combined_spatial_crosscorrelations$date, na.rm = TRUE)))
    cat(sprintf("- Distance lags analyzed: %s km\n", paste(unique(combined_spatial_crosscorrelations$distance_lag_km), collapse = ", ")))
    
    # Print correlogram summary by class (correlation at different lags)
    for (class in unique(overall_summary$class_label)) {
        cat(sprintf("\n- %s correlogram:\n", class))
        class_data = overall_summary[overall_summary$class_label == class, ]
        for (i in 1:nrow(class_data)) {
            cat(sprintf("  %g km: Pearson %.3f, Spearman %.3f (n=%d obs)\n",
                       class_data$distance_lag_km[i], class_data$mean_pearson[i], 
                       class_data$mean_spearman[i], class_data$total_observations[i]))
        }
    }
}

if (length(successful_sites) > 0) {
    cat("\n✓ SUCCESSFUL SITES:\n")
    for (site in successful_sites) {
        result = all_results[[site]]
        cat(sprintf("  - %-20s: %d dates, %d classes, %d lags\n", 
                   site, result$n_dates_processed, result$n_irrigation_classes, length(result$distance_lags)))
    }
}

if (length(failed_sites) > 0) {
    cat("\n✗ FAILED SITES:\n")
    for (site in failed_sites) {
        cat(sprintf("  - %s\n", site))
    }
}

cat("\n=== SPATIAL CROSS-CORRELATION ANALYSIS COMPLETE ===\n")
cat("Output files for each site:\n")
cat("- spatial_crosscorrelations_by_date_and_class.csv: Detailed time series of spatial cross-correlations\n")
cat("- spatial_crosscorrelation_summary_by_class_and_lag.csv: Summary statistics by irrigation class and distance lag\n")
cat("- correlogram_pearson_wide_format.csv: Pearson correlograms in wide format for plotting\n")
cat("- correlogram_spearman_wide_format.csv: Spearman correlograms in wide format for plotting\n")
cat("- esi_validity_summary.csv: ESI data quality summary\n")
cat("- irrigation_clipped.tif: Irrigation map clipped to site extent\n")
cat("\nCombined output files:\n")
cat("- all_sites_spatial_crosscorrelations_combined.csv: All individual observations\n")
cat("- spatial_crosscorrelation_site_summary.csv: Summary by site, class, and lag\n")
cat("- spatial_crosscorrelation_overall_summary.csv: Overall summary by irrigation class and lag\n")

cat("\nInterpretation of cross-correlation results:\n")
cat("- distance_lag_km: Spatial separation distance between pixel pairs\n")
cat("- pearson_correlation/spearman_correlation: Cross-correlation coefficient at each lag\n")
cat("- High correlation at lag 0: Indices agree well at same locations\n")
cat("- High correlation at small lags: Spatial spillover effects exist\n")
cat("- Correlation decay pattern: Shows spatial influence distance\n")
cat("- Negative correlations at large lags: Potential spatial phase shifts\n")

if (length(failed_sites) > 0) {
    cat("\nTroubleshooting tips for failed sites:\n")
    cat("1. Check data directory paths and file naming conventions\n")
    cat("2. Verify ESI data quality (images must meet 66% valid pixel threshold)\n")
    cat("3. Ensure sufficient overlap between SMADI and ESI data\n")
    cat("4. Check irrigation map coverage for the site extent\n")
    cat("5. Verify sufficient pixel pairs at each distance lag (min 30 pairs)\n")
    cat("6. Consider reducing max_pairs_per_lag if memory issues occur\n")
    cat("7. Check available memory for distance matrix calculations\n")
}
