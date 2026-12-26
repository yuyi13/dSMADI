#!/usr/bin/env Rscript
# Script: figS12_moisture_regimes.R
# Objective: Reproduce Fig. S12 of the dSMADI paper: bootstrap distributions of the Spearman correlation (R) between weekly 100 m dSMADI and tower-derived ESI within the dry, intermediate and wet terciles of in-situ surface soil moisture at 10 OzFlux sites, with the numbers of weeks.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figS12_bootstrap_correlations.csv, figS12_number_of_weeks.csv
# Outputs: scripts/figures/outputs/figS12_moisture_regimes.png
# Usage: Rscript scripts/figures/figS12_moisture_regimes.R
# Dependencies: base R
# Plotting adapted from the original analysis code: 21_supp_figures.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "raincloud_utils.R"))

# Terciles of in-situ surface soil moisture (SM), in plotting order.
TERCILES        <- c("dry", "intermediate", "wet")
TERCILE_LABELS  <- c("Dry tercile of in-situ SM", "Intermediate tercile of in-situ SM", "Wet tercile of in-situ SM")
TERCILE_COLOURS <- NEJM_COLOURS[c("red", "yellow", "blue")]

# One panel: a rain cloud of the 2,000 bootstrap replicates per tercile, of
# which 120 appear as points. `weeks` is the row of the site in the table of
# the numbers of weeks.
draw_site_panel <- function(replicates, weeks, title, label_y_axis) {
  plot(
    NA,
    xlim = c(0.4, 3.6),
    ylim = c(-1, 1),
    xaxt = "n",
    yaxt = "n",
    xlab = "",
    ylab = "",
    xaxs = "i"
  )
  if (label_y_axis) {
    minus_axis(2, seq(-1, 1, 0.5))
  } else {
    axis(2, at = seq(-1, 1, 0.5), labels = FALSE)
  }
  abline(h = 0, col = "grey40")

  for (tercile_index in seq_along(TERCILES)) {
    raincloud(
      replicates[[TERCILES[tercile_index]]], tercile_index + 0.06, TERCILE_COLOURS[tercile_index],
      cloud_width  = 0.40,
      offset       = 0.19,
      box_width    = 0.09,
      jitter_width = 0.085,
      max_points   = 120,
      point_cex    = 0.55
    )
  }

  # Weeks in total and, in parentheses, in the three terciles.
  week_text <- sprintf("N = %d (%d, %d, %d)", weeks$n_weeks, weeks$n_dry, weeks$n_intermediate, weeks$n_wet)
  text(0.5, 0.9, week_text, adj = c(0, 0.5), cex = 0.68)
  panel_title(title, cex = 0.95)
}

replicate_df <- read.csv(source_data_path("figS12_bootstrap_correlations.csv"), stringsAsFactors = FALSE)
week_df      <- read.csv(source_data_path("figS12_number_of_weeks.csv"), stringsAsFactors = FALSE)

# The 10 sites with at least 60 weeks, in the site order of the figures.
sites <- SITE_ORDER[SITE_ORDER %in% week_df$siteid]

draw_figure <- function() {
  set_base_style()
  par(mfrow = c(2, 5), cex = 1, mar = c(0.8, 1.2, 1.9, 0.5), oma = c(2.2, 3.6, 0.3, 0), mgp = c(2.6, 0.7, 0))
  set.seed(JITTER_SEED)

  for (site_index in seq_along(sites)) {
    siteid <- sites[site_index]
    draw_site_panel(
      replicates   = replicate_df[replicate_df$siteid == siteid, ],
      weeks        = week_df[week_df$siteid == siteid, ],
      title        = paste0("(", letters[site_index], ") ", site_label(siteid)),
      label_y_axis = site_index %in% c(1, 6)
    )
  }

  mtext("Spearman R (dSMADI, tower ESI)", side = 2, outer = TRUE, line = 2.2, las = 0, cex = 1)
  bottom_key(TERCILE_LABELS, with_alpha(TERCILE_COLOURS), y = 0.03, cex = 0.95, gap = 0.035)
}

save_png("figS12_moisture_regimes.png", width = 2600, height = 1700, res = 290, draw = draw_figure)

# Replicates beyond the whiskers over all 30 clouds, whose share the caption
# states.
all_clouds   <- unlist(lapply(replicate_df[TERCILES], split, replicate_df$siteid), recursive = FALSE)
n_not_drawn  <- sum(vapply(all_clouds, function(x) sum(!is_shown(x)), numeric(1)))
n_replicates <- length(unlist(all_clouds))
message(
  "Replicates beyond the whiskers (not drawn): ", n_not_drawn, " of ", n_replicates,
  " (", round(100 * n_not_drawn / n_replicates, 1), "%)"
)
