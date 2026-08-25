#!/usr/bin/env Rscript
# Script: fig_12_spatial_cor.R
# Objective: Plot dual-panel spatial correlation barplots for full and zoomed extents with consistent class ordering.
# Author: Yi Yu (yi.yu.phd@gmail.com)
# Created: 2026-03-18
# Last updated: 2026-08-25
# Inputs: spatial_correlations_by_date_and_class_full.csv; spatial_correlations_by_date_and_class_zoomed.csv.
# Outputs: /g/data/ym05/agri_drought/figures/SMADI_local/spatial_correlation_dual_panel.png; console summary statistics.
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au/fig_12_spatial_cor.R
# Dependencies: R packages ggsci; base R graphics and stats.

# Load required libraries
library(ggsci)

# Set color palette and plotting order
SCICOL = pal_nejm('default', alpha=0.5)(8)
class_order = c('rainfed', 'irrigated', 'non_crop')
class_colors = c(
    rainfed = SCICOL[1],
    irrigated = SCICOL[2],
    non_crop = SCICOL[7]
)
class_legend_labels = c(
    rainfed = 'Rainfed',
    irrigated = 'Irrigated',
    non_crop = 'Non-crop'
)

# Read both spatial correlation datasets
data_full = read.csv('/g/data/ym05/agri_drought/8_cropland_spatial_cor_v2/spatial_correlations_by_date_and_class_full.csv', stringsAsFactors = FALSE)
data_zoomed = read.csv('/g/data/ym05/agri_drought/8_cropland_spatial_cor_v2/spatial_correlations_by_date_and_class_zoomed.csv', stringsAsFactors = FALSE)

# Function to process data for plotting
process_data = function(data, filter_irrigated = TRUE) {
    # Filter to exclude the combined class summary and keep only valid classes
    plot_data = data[data$irrigation_class != 999 & !is.na(data$abs_spearman_correlation), ]

    if (filter_irrigated) {
        # Filter dates where irrigated class has > 1e5 pixels
        irrigated_data = plot_data[plot_data$class_label == 'irrigated', ]
        valid_dates = irrigated_data$date[irrigated_data$n_pixels > 1e5]
        plot_data = plot_data[plot_data$date %in% valid_dates, ]
    }

    # Convert date to text format for x-axis (dd Mon yyyy format)
    plot_data$date_text = format(as.Date(plot_data$date), '%d %b %Y')

    return(plot_data)
}

# Function to create correlation matrix
create_correlation_matrix = function(plot_data) {
    # Get unique dates in chronological order
    unique_dates = unique(plot_data$date_text)

    # Reorder classes explicitly for plotting while keeping only available classes
    class_mapping = unique(plot_data[, c('irrigation_class', 'class_label')])
    unique_classes = class_order[class_order %in% class_mapping$class_label]

    n_classes = length(unique_classes)
    n_dates = length(unique_dates)

    # Create matrix for barplot (rows = classes, columns = dates)
    correlation_matrix = matrix(NA, nrow = n_classes, ncol = n_dates)
    rownames(correlation_matrix) = unique_classes
    colnames(correlation_matrix) = unique_dates

    # Fill the matrix
    for (i in 1:nrow(plot_data)) {
        date_idx = which(unique_dates == plot_data$date_text[i])
        class_idx = which(unique_classes == plot_data$class_label[i])
        correlation_matrix[class_idx, date_idx] = plot_data$abs_spearman_correlation[i]
    }

    return(list(matrix = correlation_matrix,
                unique_dates = unique_dates,
                unique_classes = unique_classes))
}

# Process both datasets
plot_data_full = process_data(data_full, filter_irrigated = TRUE)
plot_data_zoomed = process_data(data_zoomed, filter_irrigated = FALSE)

# Create correlation matrices for both datasets
full_results = create_correlation_matrix(plot_data_full)
zoomed_results = create_correlation_matrix(plot_data_zoomed)

# Ensure consistent date range across both panels
common_dates = intersect(full_results$unique_dates, zoomed_results$unique_dates)

# Filter matrices to common dates
full_matrix = full_results$matrix[, colnames(full_results$matrix) %in% common_dates, drop = FALSE]
zoomed_matrix = zoomed_results$matrix[, colnames(zoomed_results$matrix) %in% common_dates, drop = FALSE]

# Reorder columns to match chronologically
date_order = order(as.Date(common_dates, format = '%d %b %Y'))
common_dates = common_dates[date_order]
full_matrix = full_matrix[, common_dates, drop = FALSE]
zoomed_matrix = zoomed_matrix[, common_dates, drop = FALSE]
full_matrix = full_matrix[class_order[class_order %in% rownames(full_matrix)], , drop = FALSE]
zoomed_matrix = zoomed_matrix[class_order[class_order %in% rownames(zoomed_matrix)], , drop = FALSE]

# Create PNG device for saving
png('/g/data/ym05/agri_drought/figures/SMADI_local/spatial_correlation_dual_panel.png',
    width = 1400, height = 1100, res = 150)

# Set up layout with different margins for each panel
layout(matrix(c(1, 2), nrow = 2, ncol = 1), heights = c(1, 1.15))

# Panel 1: Full area analysis (minimal bottom margin, no date labels needed)
par(family = "Arial", mar = c(1, 4.5, 3, 1), oma = c(6, 0, 2, 0), xpd = FALSE)

n_classes_full = nrow(full_matrix)
n_dates = ncol(full_matrix)

barplot_full = barplot(full_matrix,
                       beside = TRUE,
                       col = class_colors[rownames(full_matrix)],
                       ylim = c(0, 0.8),
                       ylab = 'Absolute Spearman Correlation',
                       names.arg = rep('', n_dates),
                       cex.lab = 1.1,
                       las = 1)

# Add grid lines for full area plot
abline(h = seq(0, 0.8, 0.1), col = 'lightgray', lty = 2, lwd = 0.5)

# Add legend at top of first panel using the same order as the bars
par(xpd = NA)
legend('top',
       legend = unname(class_legend_labels[rownames(full_matrix)]),
       fill = class_colors[rownames(full_matrix)],
       bty = 'n',
       cex = 1.1,
       ncol = length(rownames(full_matrix)),
       title = 'Cropland class',
       inset = c(0, -0.08))

# Panel 2: Zoomed area analysis (larger bottom margin for date labels)
par(family = "Arial", mar = c(5, 4.5, 1, 1), xpd = FALSE)

n_classes_zoomed = nrow(zoomed_matrix)

barplot_zoomed = barplot(zoomed_matrix,
                         beside = TRUE,
                         col = class_colors[rownames(zoomed_matrix)],
                         ylim = c(0, 0.8),
                         ylab = 'Absolute Spearman Correlation',
                         names.arg = rep('', n_dates),
                         cex.lab = 1.1,
                         las = 1)

# Add grid lines for zoomed area plot
abline(h = seq(0, 0.8, 0.1), col = 'lightgray', lty = 2, lwd = 0.5)

# Add x-axis labels aligned with bar groups for the bottom panel
par(xpd = TRUE)
date_positions_zoomed = colMeans(barplot_zoomed)
text(date_positions_zoomed, par('usr')[3] - 0.05,
     labels = common_dates,
     srt = 45,
     adj = c(1, 1),
     cex = 1.0)

# Add x-axis label in outer margin
mtext('Date', side = 1, line = 3, cex = 1.1, outer = TRUE)

# Close the device to save the file
dev.off()

# Print summary information
cat('Dual-panel plot saved to: /g/data/ym05/agri_drought/figures/SMADI_local/spatial_correlation_dual_panel.png\n')
cat(sprintf('Number of common dates: %d\n', length(common_dates)))
cat(sprintf('Date range: %s to %s\n', min(common_dates), max(common_dates)))

# Print summary statistics for both datasets
cat('\n=== FULL AREA SUMMARY STATISTICS ===\n')
for (i in 1:nrow(full_matrix)) {
    class_data = full_matrix[i, ]
    class_data = class_data[!is.na(class_data)]

    cat(sprintf('%s:\n', rownames(full_matrix)[i]))
    cat(sprintf('  Mean correlation: %.3f ± %.3f\n', mean(class_data), sd(class_data)))
    cat(sprintf('  Median correlation: %.3f\n', median(class_data)))
    cat(sprintf('  Range: %.3f - %.3f\n', min(class_data), max(class_data)))
    cat(sprintf('  Number of observations: %d\n\n', length(class_data)))
}

cat('\n=== ZOOMED AREA SUMMARY STATISTICS ===\n')
for (i in 1:nrow(zoomed_matrix)) {
    class_data = zoomed_matrix[i, ]
    class_data = class_data[!is.na(class_data)]

    cat(sprintf('%s:\n', rownames(zoomed_matrix)[i]))
    cat(sprintf('  Mean correlation: %.3f ± %.3f\n', mean(class_data), sd(class_data)))
    cat(sprintf('  Median correlation: %.3f\n', median(class_data)))
    cat(sprintf('  Range: %.3f - %.3f\n', min(class_data), max(class_data)))
    cat(sprintf('  Number of observations: %d\n\n', length(class_data)))
}

# Statistical comparison between scales
cat('\n=== SCALE COMPARISON ANALYSIS ===\n')
common_classes = intersect(rownames(full_matrix), rownames(zoomed_matrix))

for (class_name in common_classes) {
    full_data = full_matrix[class_name, ]
    zoomed_data = zoomed_matrix[class_name, ]

    # Remove NA values
    full_data = full_data[!is.na(full_data)]
    zoomed_data = zoomed_data[!is.na(zoomed_data)]

    if (length(full_data) > 1 && length(zoomed_data) > 1) {
        # Perform two-sample t-test
        t_test = t.test(full_data, zoomed_data)

        cat(sprintf('%s class comparison:\n', class_name))
        cat(sprintf('  Full area mean: %.3f\n', mean(full_data)))
        cat(sprintf('  Zoomed area mean: %.3f\n', mean(zoomed_data)))
        cat(sprintf('  Difference: %.3f\n', mean(zoomed_data) - mean(full_data)))
        cat(sprintf('  t-statistic: %.3f\n', t_test$statistic))
        cat(sprintf('  p-value: %.3f\n', t_test$p.value))
        cat(sprintf('  95%% CI for difference: [%.3f, %.3f]\n\n',
                   t_test$conf.int[1], t_test$conf.int[2]))
    }
}
