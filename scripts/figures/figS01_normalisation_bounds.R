#!/usr/bin/env Rscript
# Script: figS01_normalisation_bounds.R
# Objective: Reproduce Fig. S1 of the dSMADI paper: sensitivity of weekly 100 m dSMADI at the 12 OzFlux tower pixels to the period of the normalisation bounds, shown as (a) the mean absolute difference, (b) the share of weeks in the same drought class and (c) the correlation with tower-derived ESI.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figS01_bounds_sensitivity.csv
# Outputs: scripts/figures/outputs/figS01_normalisation_bounds.png
# Usage: Rscript scripts/figures/figS01_normalisation_bounds.R
# Dependencies: base R
# Plotting adapted from the original analysis code: 21_supp_figures.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "raincloud_utils.R"))

# The four groups of test periods, in plotting order. The first one pools the
# eight variants that leave out one year (12 sites x 8 years = 96 cases); each
# of the others is one variant (12 sites).
GROUP_LABELS  <- c("Leave one year out", "Without 2019\u20132020", "2016\u20132019 only", "2020\u20132023 only")
GROUP_COLOURS <- NEJM_COLOURS[c("slate", "red", "yellow", "blue")]
REFERENCE_PERIOD  <- "reference_2016_2023"
WITHOUT_2019_2020 <- "excl_2019_2020"

# Number of the group (1 to 4) that a variant of the bounds belongs to; the
# reference period belongs to none.
group_of <- function(variant) {
  single_variants <- c(WITHOUT_2019_2020, "first_half_2016_2019", "second_half_2020_2023")
  ifelse(grepl("^leave_out_", variant), 1, match(variant, single_variants) + 1)
}

# Labels below the axis, turned by 40 degrees and ending at their tick marks.
draw_angled_labels <- function(at, labels) {
  usr <- par("usr")
  text(at, usr[3] - 0.035 * diff(usr[3:4]), labels, srt = 40, adj = c(1, 1), xpd = NA, cex = 0.86)
}

# One panel with a rain cloud per group. `values` is a list with the values of
# the four groups.
draw_cloud_panel <- function(values, y_limits, y_title, title) {
  plot(
    NA,
    xlim = c(0.4, 4.6),
    ylim = y_limits,
    xaxt = "n",
    xlab = "",
    ylab = y_title,
    xaxs = "i"
  )
  for (group in seq_along(values)) {
    raincloud(
      values[[group]], group, GROUP_COLOURS[group],
      cloud_width  = 0.36,
      offset       = 0.17,
      box_width    = 0.08,
      jitter_width = 0.07,
      point_cex    = 0.8
    )
  }
  axis(1, at = seq_along(values), labels = FALSE)
  draw_angled_labels(seq_along(values), GROUP_LABELS)
  panel_title(title)
}

# Correlation of each site with ESI under the bounds without 2019 and 2020
# against that under the bounds of all eight years, with the line of equality.
draw_correlation_panel <- function(r_reference, r_without, title) {
  plot(
    r_reference, r_without,
    type = "n",
    xlim = c(-1, 0.2),
    ylim = c(-1, 0.2),
    xaxt = "n",
    yaxt = "n",
    xlab = "R, bounds of 2016\u20132023",
    ylab = "R, bounds without 2019\u20132020"
  )
  abline(0, 1, col = "grey40")
  points(
    r_reference, r_without,
    pch = 21,
    bg  = with_alpha(NEJM_COLOURS[["blue"]]),
    col = EDGE_COLOUR,
    cex = 1.7,
    lwd = 0.9
  )
  minus_axis(1, seq(-1, 0.2, 0.4))
  minus_axis(2, seq(-1, 0.2, 0.4))
  panel_title(title)
}

bounds_df <- read.csv(source_data_path("figS01_bounds_sensitivity.csv"), stringsAsFactors = FALSE)

# Values of the four groups; split() leaves out the reference period and keeps
# the row order, which decides the jitter of the points.
mean_differences   <- split(bounds_df$mad, group_of(bounds_df$variant))
same_class_percent <- split(100 * bounds_df$class_same, group_of(bounds_df$variant))

# Correlations with ESI, one value per site in the site order of the figures.
r_reference <- bounds_df$rho_esi[match(paste(SITE_ORDER, REFERENCE_PERIOD), paste(bounds_df$siteid, bounds_df$variant))]
r_without   <- bounds_df$rho_esi[match(paste(SITE_ORDER, WITHOUT_2019_2020), paste(bounds_df$siteid, bounds_df$variant))]

draw_figure <- function() {
  set_base_style()
  par(mfrow = c(1, 3), cex = 1, mar = c(6.0, 4.2, 1.9, 0.5), mgp = c(2.9, 0.7, 0))
  set.seed(JITTER_SEED)

  draw_cloud_panel(mean_differences, c(0, 0.18), "Mean absolute difference", "(a) Weekly dSMADI")
  draw_cloud_panel(same_class_percent, c(40, 100), "Weeks in the same class (%)", "(b) Drought class")
  draw_correlation_panel(r_reference, r_without, "(c) R with tower ESI")
}

save_png("figS01_normalisation_bounds.png", width = 2600, height = 1420, res = 300, draw = draw_figure)

# Cases beyond the whiskers, whose numbers the caption states.
message(
  "Cases of the leave-one-year-out group beyond the whiskers (not drawn): ",
  sum(!is_shown(mean_differences[[1]])), " of ", length(mean_differences[[1]]), " in (a), ",
  sum(!is_shown(same_class_percent[[1]])), " of ", length(same_class_percent[[1]]), " in (b)"
)
