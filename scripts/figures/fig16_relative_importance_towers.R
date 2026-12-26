#!/usr/bin/env Rscript
# Script: fig_17_relaimpo_stacked.R
# Objective: Plot the relative importance of each SMADI component as site-level stacked bars.
# Author: Yi Yu (yi.yu.phd@gmail.com)
# Created: 2026-03-17
# Last updated: 2026-08-25
# Inputs: /g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv; /g/data/ym05/agri_drought/4_smadi_extracted/in_situ/ci/*_ci_in_situ.csv; /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/rel_imp_deterministic.R
# Outputs: /g/data/ym05/agri_drought/figures/rel_imp_smadi_components.png; /g/data/ym05/agri_drought/figures/legend.png
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au/fig_17_relaimpo_stacked.R
# Dependencies: lubridate, relaimpo, vioplot, ggsci

# Source the new deterministic importance function
source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/rel_imp_deterministic.R')
library(lubridate)
library(relaimpo)

# need to run 8_in_situ_norm.R first
path2ci    = '/g/data/ym05/agri_drought/4_smadi_extracted/in_situ/ci/'
path2smadi = '/g/data/ym05/agri_drought/4_smadi_extracted/in_situ/extracted/'

site_df    = read.csv('/g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv')

rel_imp_df = data.frame(matrix(nrow=12, ncol=3))

for (i in 1:nrow(site_df)){

    sitename = site_df$sitename[i]
    smadi_df = read.csv(paste0(path2ci, sitename, '_ci_in_situ.csv'))

    # consider the time lag of vegetation
    smadi_df$vci_ub_lag    = c(smadi_df$vci_ub[15:length(smadi_df$vci_ub)], rep(NA, 14))

    smadi_df$smadi_in_situ = smadi_df$rsmci * smadi_df$rtci / smadi_df$vci_ub_lag
    smadi_df$smadi_in_situ_log = log(smadi_df$smadi_in_situ + 1, base = 40)

    smadi_df[smadi_df == 0 | smadi_df == Inf] = NA
    smadi_df = na.omit(smadi_df)

    # combine time series
    combined_ts = c(smadi_df$smadi_in_situ_log, smadi_df$rsmci, smadi_df$rtci, smadi_df$vci_ub_lag)

    # calculate relative importance
    rel_imp_taylor = rel_imp_deterministic(combined_ts, method = "taylor")

    rel_imp_df[i,] = rel_imp_taylor
}

names(rel_imp_df) = c('rsmci', 'rtci', 'vci_lag')
rel_imp_df = as.data.frame(rel_imp_df / rowSums(rel_imp_df))

round_to_sum = function(x, digits = 2, total = 1) {

    scale_factor = 10^digits
    scaled_values = x * scale_factor
    rounded_down = floor(scaled_values + 1e-8)
    remainder = as.integer(round(total * scale_factor - sum(rounded_down)))

    if (remainder > 0) {
        remainder_order = order(scaled_values - rounded_down, decreasing = TRUE)
        rounded_down[remainder_order[1:remainder]] = rounded_down[remainder_order[1:remainder]] + 1
    }

    if (remainder < 0) {
        remainder_order = order(scaled_values - rounded_down, decreasing = FALSE)
        rounded_down[remainder_order[1:abs(remainder)]] = rounded_down[remainder_order[1:abs(remainder)]] - 1
    }

    rounded_down / scale_factor
}

# plot the relative importance
library(vioplot)
library(ggsci)

# adjust the rows to group them based on land cover / vegetation contribution
rel_imp_df$sitename = site_df$sitename
rel_imp_df$siteid = site_df$siteid
adjusted_df = rel_imp_df[c(2,6,10,12,4,5,11,1,3,7,8,9),] # based on land cover
veg_ord_df  = rel_imp_df[order(rel_imp_df$vci_lag, decreasing = TRUE),]
bar_values  = t(as.matrix(veg_ord_df[,1:3]))
label_values = t(apply(as.matrix(veg_ord_df[,1:3]), 1, round_to_sum, digits = 2))
label_matrix = t(label_values)
stack_midpoints = apply(bar_values, 2, cumsum) - (bar_values / 2)
stack_tops = apply(bar_values, 2, cumsum)
component_label_cex = 2.5
small_segment_threshold = 0.08
vertical_edge_padding = 0.01

SCICOL = pal_nejm('default', alpha=0.4)(8)

png('/g/data/ym05/agri_drought/figures/rel_imp_smadi_components.png', width = 1600, height = 800)

# Set up the plotting window with appropriate margins
par(family = "Arial", mar = c(8, 4, 4, 0.5)) # Bottom, left, top, right margins

# Create the stacked bar plot
bp <- barplot(bar_values,
            col = SCICOL[c(2, 1, 7)], # Colours for rSMCI, rTCI, VCI_lag         
            space = 0.2,
            ylim = c(0,1),
            names.arg = rep(NA,12), 
            xlab = '',
            ylab = '',
            main = '',
            cex.axis  = 2.5
)

text(x = bp,                   # X-coordinates from barplot
    y = -0.05,                 # Position below the bars
    labels = veg_ord_df$siteid,# Use site ID
    srt = 0,                   # Rotate text 45 degrees
    xpd = TRUE,                # Allow plotting outside the plot region
    cex = 2.5
)

label_rotation = if (par("las") %in% c(0, 3)) 90 else 0
label_x = rep(bp, each = nrow(bar_values))
label_y = as.vector(stack_midpoints)
label_top_y = as.vector(stack_tops) - vertical_edge_padding
label_strings = formatC(as.vector(label_matrix), format = 'f', digits = 2)
small_segment_idx = as.vector(bar_values) < small_segment_threshold

text(x = label_x[!small_segment_idx],
     y = label_y[!small_segment_idx],
     labels = label_strings[!small_segment_idx],
     srt = label_rotation,
     adj = c(0.5, 0.5),
     cex = component_label_cex)

text(x = label_x[small_segment_idx],
     y = label_top_y[small_segment_idx],
     labels = label_strings[small_segment_idx],
     srt = label_rotation,
     adj = c(1, 0.5),
     cex = component_label_cex)

dev.off()

# add legend
png('/g/data/ym05/agri_drought/figures/legend.png', width = 800, height = 800)

par(family = "Arial")

# Add empty plot with no axes
plot(10, type = "n", axes = FALSE, xlab = "", ylab = "")

legend('center',
       xpd = TRUE,          # Allow plotting outside the plot region
       legend = c("rSMCI", "rTCI", expression(VCI[lag])),
       fill = SCICOL[c(2, 1, 7)],
       bty = "n",
       horiz = TRUE,        # Make legend horizontal
       cex  = 2.5,
       x.intersp = 0.5      # Reduce spacing between legend items
)

dev.off()
