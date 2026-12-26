#!/usr/bin/env Rscript
# Script: figS15_uncertainty.R
# Objective: Reproduce Fig. S15 of the dSMADI paper: propagated uncertainty of weekly 100 m dSMADI, shown as (a-d) the 5th to 95th percentile envelope of 500 Monte Carlo realisations at CPR, RIG, WHR and YNC and (e) the median weekly standard deviation (SD) at the 12 OzFlux tower pixels for each source of uncertainty.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figS15_weekly_envelopes.csv, figS15_weekly_sd_by_source.csv
# Outputs: scripts/figures/outputs/figS15_uncertainty.png
# Usage: Rscript scripts/figures/figS15_uncertainty.R
# Dependencies: base R
# Plotting adapted from the original analysis code: 21_supp_figures.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "raincloud_utils.R"))

# Sites and period of the time-series panels (a-d).
SERIES_SITES   <- c("CPR", "RIG", "WHR", "YNC")
SERIES_PERIOD  <- as.Date(c("2016-01-01", "2023-12-31"))
SERIES_COLOUR  <- NEJM_COLOURS[["blue"]]
ENVELOPE_ALPHA <- 0.3

# Sources of uncertainty of panel (e), in plotting order. The three components
# have the colours of Figs. 16, S11 and S16. The first line of the VCI label
# holds a subscript, which a text label cannot carry; it is added separately.
SOURCE_LABELS <- c(
  soil_moisture_only_persistent    = "rSMCI\nonly",
  lst_only_persistent              = "rTCI\nonly",
  ndvi_only_persistent             = "\nonly",
  all_inputs_independent           = "All components\n(independent)",
  all_inputs_persistent            = "All components\n(persistent)",
  bounds_only                      = "Bounds\nonly",
  all_inputs_persistent_and_bounds = "All components\nand bounds"
)
SOURCES        <- names(SOURCE_LABELS)
SOURCE_COLOURS <- NEJM_COLOURS[c("blue", "red", "yellow", "slate", "purple", "green", "pink")]

# One time-series panel: the envelope of the realisations and the weekly index.
draw_series_panel <- function(site_df, title) {
  par(mar = c(1.7, 4.3, 1.8, 0.5))
  plot(
    site_df$week, site_df$reference,
    type = "n",
    xlim = SERIES_PERIOD,
    ylim = c(0, 1),
    xlab = "",
    ylab = "dSMADI",
    xaxs = "i",
    yaxt = "n"
  )
  axis(2, at = c(0, 0.5, 1))

  # The envelope is drawn in contiguous runs of weeks, so that gaps in the
  # record remain visible.
  runs       <- rle(is.finite(site_df$q05) & is.finite(site_df$q95))
  run_ends   <- cumsum(runs$lengths)
  run_starts <- run_ends - runs$lengths + 1
  for (run in which(runs$values)) {
    run_df <- site_df[run_starts[run]:run_ends[run], ]
    polygon(
      c(run_df$week, rev(run_df$week)),
      c(run_df$q05, rev(run_df$q95)),
      col    = with_alpha(SERIES_COLOUR, ENVELOPE_ALPHA),
      border = NA
    )
  }
  lines(site_df$week, site_df$reference, col = SERIES_COLOUR, lwd = 1.2)
  panel_title(title)
}

# Panel (e): a rain cloud of the 12 sites for each source of uncertainty.
draw_source_panel <- function(sd_df, title) {
  par(mar = c(3.3, 4.3, 1.9, 0.5))
  plot(
    NA,
    xlim = c(0.45, length(SOURCES) + 0.55),
    ylim = c(0, 0.12),
    xaxt = "n",
    xlab = "",
    ylab = "Weekly SD of dSMADI",
    xaxs = "i"
  )
  for (source_index in seq_along(SOURCES)) {
    raincloud(
      sd_df$sd_median[sd_df$scenario == SOURCES[source_index]], source_index, SOURCE_COLOURS[source_index],
      cloud_width  = 0.34,
      offset       = 0.15,
      box_width    = 0.06,
      jitter_width = 0.05,
      point_cex    = 1.0
    )
  }

  # Both sets of labels are aligned by their tops, so that the baselines agree.
  usr     <- par("usr")
  label_y <- usr[3] - 0.045 * diff(usr[3:4])
  text(seq_along(SOURCES), label_y, unname(SOURCE_LABELS), xpd = NA, adj = c(0.5, 1), cex = 0.85)
  text(match("ndvi_only_persistent", SOURCES), label_y, expression(VCI[lag]), xpd = NA, adj = c(0.5, 1), cex = 0.85)
  panel_title(title)
}

envelope_df      <- read.csv(source_data_path("figS15_weekly_envelopes.csv"), stringsAsFactors = FALSE)
envelope_df$week <- as.Date(envelope_df$week)
sd_df            <- read.csv(source_data_path("figS15_weekly_sd_by_source.csv"), stringsAsFactors = FALSE)

draw_figure <- function() {
  set_base_style()
  par(oma = c(1.9, 0, 0, 0))
  layout(matrix(seq_len(5), ncol = 1), heights = c(1, 1, 1, 1, 1.75))
  par(cex = 1, mgp = c(2.7, 0.7, 0))

  for (site_index in seq_along(SERIES_SITES)) {
    siteid <- SERIES_SITES[site_index]
    draw_series_panel(
      envelope_df[envelope_df$siteid == siteid, ],
      paste0("(", letters[site_index], ") ", site_label(siteid))
    )
  }

  set.seed(JITTER_SEED)
  draw_source_panel(sd_df, "(e) Propagated uncertainty across the 12 sites, by source")
  bottom_key(
    c("Weekly dSMADI", "5th to 95th percentile of the realisations"),
    c(SERIES_COLOUR, with_alpha(SERIES_COLOUR, ENVELOPE_ALPHA)),
    y     = 0.018,
    type  = c("line", "band"),
    cex   = 0.95,
    title = "Panels (a\u2013d):",
    lwd   = 1.6
  )
}

save_png("figS15_uncertainty.png", width = 2600, height = 2750, res = 280, draw = draw_figure)
