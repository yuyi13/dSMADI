#!/usr/bin/env Rscript
# Script: figS10_controlled_contrasts.R
# Objective: Reproduce Fig. S10 of the dSMADI paper: change in agreement with tower-derived ESI (minus the difference in Spearman R) between six pairs of index configurations at the 12 OzFlux tower pixels, with the median of each pair.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figS10_controlled_contrasts.csv
# Outputs: scripts/figures/outputs/figS10_controlled_contrasts.png
# Usage: Rscript scripts/figures/figS10_controlled_contrasts.R
# Dependencies: base R
# Plotting adapted from the original analysis code: 21_supp_figures.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "raincloud_utils.R"))

# The six pairs in plotting order, with their labels below the axis. A positive
# change means that the first configuration of the pair agrees more strongly
# with ESI.
CONTRAST_LABELS <- c(
  published_100m_vs_5km    = "(a) Published:\n100 m dSMADI\nvs 5 km SMADI",
  support_only_100m_vs_5km = "(b) Same inputs:\n100 m vs\n5 km mean",
  sm_product_at_100m       = "(c) SM at 100 m:\nS-GRAFS\nvs SMAP",
  sm_product_at_5km        = "(d) SM at 5 km:\nS-GRAFS\nvs SMAP",
  fusion_vs_native         = "(e) Fused 100 m\nvs native inputs\nwithout fusion",
  same_sm_smap_100m_vs_5km = "(f) Same SMAP SM:\nfused 100 m\nvs 5 km"
)
CONTRASTS        <- names(CONTRAST_LABELS)
CONTRAST_COLOURS <- NEJM_COLOURS[c("red", "blue", "yellow", "green", "purple", "slate")]

contrast_df <- read.csv(source_data_path("figS10_controlled_contrasts.csv"), stringsAsFactors = FALSE)

draw_figure <- function() {
  set_base_style()
  par(mar = c(4.6, 4.6, 0.8, 0.5), mgp = c(3.0, 0.7, 0))
  plot(
    NA,
    xlim = c(0.45, length(CONTRASTS) + 0.55),
    ylim = c(-0.25, 0.25),
    xaxt = "n",
    yaxt = "n",
    xlab = "",
    ylab = "Change in agreement with tower ESI (\u2212\u0394R)",
    xaxs = "i"
  )
  minus_axis(2, seq(-0.2, 0.2, 0.1))
  abline(h = 0, col = "grey40")

  set.seed(JITTER_SEED)
  for (contrast_index in seq_along(CONTRASTS)) {
    changes <- contrast_df$delta_agreement[contrast_df$contrast == CONTRASTS[contrast_index]]
    raincloud(
      changes, contrast_index, CONTRAST_COLOURS[contrast_index],
      cloud_width  = 0.34,
      offset       = 0.15,
      box_width    = 0.06,
      jitter_width = 0.05,
      point_cex    = 1.1
    )
    median_label <- gsub("-", "\u2212", sprintf("Median %+.2f", median(changes)), fixed = TRUE)
    text(contrast_index, 0.228, median_label, cex = 0.85)
  }

  usr <- par("usr")
  text(
    seq_along(CONTRASTS), usr[3] - 0.035 * diff(usr[3:4]), unname(CONTRAST_LABELS),
    xpd = NA,
    adj = c(0.5, 1),
    cex = 0.85
  )
}

save_png("figS10_controlled_contrasts.png", width = 2600, height = 1500, res = 290, draw = draw_figure)
