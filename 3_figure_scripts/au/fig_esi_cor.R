#!/usr/bin/env Rscript
# Script: fig_esi_cor.R
# Objective: Reproduce the Australian dSMADI paper figure associated with fig_esi_cor.R.
# Author: Yi Yu
# Created: 2026-03-18
# Last updated: 2026-08-25
# Inputs: External processed dSMADI products documented in the script body.
# Outputs: Publication figure files at paths documented in the script body.
# Usage: Rscript 3_figure_scripts/au/fig_esi_cor.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   Plot SMADI-ESI correlation maps for all study sites
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-07-20
# Creates 4x3 layout plot with spectral color ramp
##################################################################

# Load required libraries
library(terra)          # Modern raster analysis
library(RColorBrewer)   # Color palettes
library(dplyr)          # Data manipulation

# Optional for enhanced plotting
# library(ggplot2)
# library(gridExtra)

# Define spectral color ramp
spectralRamp = colorRampPalette(RColorBrewer::brewer.pal(11, 'Spectral'))

# Function to plot correlation maps in 4x3 layout
plot_correlation_maps = function(base_output_dir, sites_csv = "0_study_sites.csv", 
                                save_plot = TRUE, plot_width = 16, plot_height = 12) {
    
    cat("=== PLOTTING CORRELATION MAPS ===\n")
    
    # Read study sites
    if (!file.exists(sites_csv)) {
        stop("Study sites CSV file not found. Please check the file path.")
    }
    
    sites_data = read.csv(sites_csv, stringsAsFactors = FALSE)
    site_names = sites_data$sitename
    
    cat(sprintf("Found %d study sites\n", length(site_names)))
    
    # Load correlation maps
    correlation_maps = list()
    available_sites = character()
    
    for (site in site_names) {
        correlation_file = file.path(base_output_dir, site, "correlation_map.tif")
        
        if (file.exists(correlation_file)) {
            tryCatch({
                cor_map = rast(correlation_file)
                correlation_maps[[site]] = cor_map
                available_sites = c(available_sites, site)
                cat(sprintf("✓ Loaded correlation map for %s\n", site))
            }, error = function(e) {
                cat(sprintf("✗ Error loading %s: %s\n", site, e$message))
            })
        } else {
            cat(sprintf("✗ File not found: %s\n", correlation_file))
        }
    }
    
    if (length(available_sites) == 0) {
        stop("No correlation maps found!")
    }
    
    cat(sprintf("Successfully loaded %d correlation maps\n", length(available_sites)))
    
    # Calculate global min/max for consistent color scale
    all_values = c()
    for (site in available_sites) {
        values_site = values(correlation_maps[[site]], na.rm = TRUE)
        all_values = c(all_values, values_site)
    }
    
    global_min = min(all_values, na.rm = TRUE)
    global_max = max(all_values, na.rm = TRUE)
    
    cat(sprintf("Global correlation range: %.4f to %.4f\n", global_min, global_max))
    
    # Ensure we have exactly 12 sites for 4x3 layout
    # If fewer sites, pad with empty plots
    plot_sites = available_sites
    if (length(plot_sites) < 12) {
        plot_sites = c(plot_sites, rep(NA, 12 - length(plot_sites)))
    } else if (length(plot_sites) > 12) {
        plot_sites = plot_sites[1:12]
        cat("Warning: More than 12 sites found. Plotting first 12 only.\n")
    }
    
    # Set up the plotting device
    if (save_plot) {
        plot_file = file.path(base_output_dir, "correlation_maps_4x3.png")
        png(plot_file, width = plot_width, height = plot_height, units = "in", res = 300)
        cat(sprintf("Saving plot to: %s\n", plot_file))
    }
    
    # Set up 4x3 layout
    par(mfrow = c(3, 4), mar = c(2, 2, 3, 1), oma = c(2, 2, 4, 2))
    
    # Create color palette
    n_colors = 64
    colors = rev(spectralRamp(n_colors))
    
    # Plot each site
    for (i in 1:12) {
        site = plot_sites[i]
        
        if (is.na(site)) {
            # Empty plot for missing sites
            plot.new()
            plot.window(xlim = c(0, 1), ylim = c(0, 1))
            text(0.5, 0.5, "No Data", cex = 1.5, col = "grey50")
        } else {
            # Plot correlation map
            cor_map = correlation_maps[[site]]
            
            plot(cor_map, 
                 col = colors,
                 zlim = c(global_min, global_max),
                 axes = FALSE,
                 legend = FALSE,
                 main = site,
                 cex.main = 1.2,
                 font.main = 2)
            
            # Add basic axes
            axis(1, cex.axis = 0.8)
            axis(2, cex.axis = 0.8)
        }
    }
    
    # Add overall title
    mtext("SMADI-rESI Temporal Correlation Maps", 
          outer = TRUE, cex = 1.8, font = 2, line = 1)
    
    # Add color legend
    # Create a separate plot for the legend
    par(fig = c(0.85, 0.95, 0.15, 0.85), new = TRUE, mar = c(0, 0, 0, 0))
    
    # Create legend data
    legend_values = seq(global_min, global_max, length.out = n_colors)
    legend_matrix = matrix(legend_values, ncol = 1)
    
    # Plot legend
    image(x = 1, y = legend_values, z = t(legend_matrix), 
          col = colors, axes = FALSE, xlab = "", ylab = "")
    
    # Add legend axis
    axis(4, at = pretty(c(global_min, global_max), n = 5), 
         labels = sprintf("%.3f", pretty(c(global_min, global_max), n = 5)),
         cex.axis = 1.0, las = 2)
    
    # Add legend title
    mtext("Correlation\nCoefficient", side = 4, line = 3, cex = 1.0, font = 2)
    
    if (save_plot) {
        dev.off()
        cat("✓ Plot saved successfully!\n")
    }
    
    # Print summary statistics
    cat("\n=== CORRELATION SUMMARY ===\n")
    summary_stats = data.frame(
        Site = available_sites,
        Min_Correlation = sapply(available_sites, function(s) {
            min(values(correlation_maps[[s]]), na.rm = TRUE)
        }),
        Max_Correlation = sapply(available_sites, function(s) {
            max(values(correlation_maps[[s]]), na.rm = TRUE)
        }),
        Mean_Correlation = sapply(available_sites, function(s) {
            mean(values(correlation_maps[[s]]), na.rm = TRUE)
        }),
        stringsAsFactors = FALSE
    )
    
    print(summary_stats)
    
    # Save summary statistics
    summary_file = file.path(base_output_dir, "correlation_summary_stats.csv")
    write.csv(summary_stats, summary_file, row.names = FALSE)
    cat(sprintf("\nSummary statistics saved to: %s\n", summary_file))
    
    return(list(
        summary_stats = summary_stats,
        global_range = c(global_min, global_max),
        available_sites = available_sites
    ))
}

# Alternative function using ggplot2 for enhanced visualization
plot_correlation_maps_ggplot = function(base_output_dir, sites_csv = "0_study_sites.csv",
                                       save_plot = TRUE, plot_width = 16, plot_height = 12) {
    
    # Check if required packages are available
    if (!requireNamespace("ggplot2", quietly = TRUE) || 
        !requireNamespace("gridExtra", quietly = TRUE)) {
        cat("ggplot2 and/or gridExtra not available. Using base R plotting instead.\n")
        return(plot_correlation_maps(base_output_dir, sites_csv, save_plot, plot_width, plot_height))
    }
    
    library(ggplot2)
    library(gridExtra)
    
    cat("=== PLOTTING CORRELATION MAPS (ggplot2) ===\n")
    
    # Read study sites
    sites_data = read.csv(sites_csv, stringsAsFactors = FALSE)
    site_names = sites_data$sitename
    
    # Load and prepare data
    plot_data_list = list()
    
    for (site in site_names) {
        correlation_file = file.path(base_output_dir, site, "correlation_map.tif")
        
        if (file.exists(correlation_file)) {
            tryCatch({
                cor_map = rast(correlation_file)
                
                # Convert to data frame for ggplot
                cor_df = as.data.frame(cor_map, xy = TRUE)
                colnames(cor_df) = c("x", "y", "correlation")
                cor_df$site = site
                
                plot_data_list[[site]] = cor_df
                cat(sprintf("✓ Prepared data for %s\n", site))
                
            }, error = function(e) {
                cat(sprintf("✗ Error processing %s: %s\n", site, e$message))
            })
        }
    }
    
    if (length(plot_data_list) == 0) {
        stop("No correlation maps could be loaded!")
    }
    
    # Combine all data
    all_data = do.call(rbind, plot_data_list)
    
    # Calculate global range
    global_min = min(all_data$correlation, na.rm = TRUE)
    global_max = max(all_data$correlation, na.rm = TRUE)
    
    # Create individual plots
    plot_list = list()
    
    for (site in names(plot_data_list)) {
        site_data = plot_data_list[[site]]
        
        p = ggplot(site_data, aes(x = x, y = y, fill = correlation)) +
            geom_raster() +
            scale_fill_gradientn(colors = rev(spectralRamp(64)),
                               limits = c(global_min, global_max),
                               name = "Correlation") +
            coord_equal() +
            theme_minimal() +
            theme(
                axis.title = element_blank(),
                axis.text = element_text(size = 8),
                plot.title = element_text(size = 12, hjust = 0.5, face = "bold"),
                legend.position = "none"
            ) +
            ggtitle(site)
        
        plot_list[[site]] = p
    }
    
    # Arrange in 4x3 grid
    combined_plot = do.call(grid.arrange, c(plot_list, ncol = 4, nrow = 3))
    
    if (save_plot) {
        plot_file = file.path(base_output_dir, "correlation_maps_4x3_ggplot.png")
        ggsave(plot_file, combined_plot, width = plot_width, height = plot_height, dpi = 300)
        cat(sprintf("✓ ggplot version saved to: %s\n", plot_file))
    }
    
    return(list(
        global_range = c(global_min, global_max),
        plot_data = all_data
    ))
}

# MAIN EXECUTION
# Set your base output directory (where all site subdirectories are located)
BASE_OUTPUT_DIR = "/g/data/ym05/agri_drought/7_esi_cor"

# Run the plotting function
tryCatch({
    # Use base R plotting (more reliable)
    results = plot_correlation_maps(
        base_output_dir = BASE_OUTPUT_DIR,
        sites_csv = "/g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv",
        save_plot = TRUE,
        plot_width = 16,
        plot_height = 12
    )
    
    cat("\n=== PLOTTING SUCCESSFUL ===\n")
    cat("Output files created:\n")
    cat("- correlation_maps_4x3.png: Main visualization\n")
    cat("- correlation_summary_stats.csv: Summary statistics\n")
    
    # Optionally, also create ggplot version if packages are available
    plot_correlation_maps_ggplot(BASE_OUTPUT_DIR,
                                 sites_csv = "/g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv",
                                 save_plot = TRUE)
    
}, error = function(e) {
    cat("Error during plotting:", e$message, "\n")
    cat("\nTroubleshooting tips:\n")
    cat("1. Check that correlation maps exist in site subdirectories\n")
    cat("2. Verify base output directory path\n")
    cat("3. Install required packages: install.packages(c('RColorBrewer'))\n")
    cat("4. Check available memory for large raster operations\n")
})
