#!/usr/bin/env Rscript
# Script: fig3_log_illu.R
# Objective: Generate a log-scaling illustration plot for the SMADI transformation and save it as a PNG.
# Author: Yi Yu (yi.yu.phd@gmail.com)
# Created: 2026-01-07
# Last updated: 2026-08-25
# Inputs: No external inputs; uses hard-coded transformation parameters in the script.
# Outputs: /g/data/ym05/agri_drought/figures/smadi_logScaling_illu.png
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au/fig_3_log_illu.R
# Dependencies: R packages ggplot2, grid

# ---- Packages ----
library(ggplot2)
library(grid)         # for unit() and grob utilities

# Base plotting font standard for R scripts; ggplot text is set separately below.
par(family = "Arial")

# ---- Data & transform ----
x <- seq(0, 40, length.out = 1200)
y <- log(x + 1, base = 40)         # base-40 mapping
df <- data.frame(x = x, y = y)

thr <- c(1, 2, 3, 4)
thr_y <- log(thr + 1, base = 40)

y_at_5 <- log(6, base = 40)

# Data frames for dashed guides clipped to shaded area (x in [0,5])
hseg_df <- data.frame(y = thr_y)                    # thresholds 1–4
vseg_df <- data.frame(x = thr)                      # thresholds 1–4
# Add x=5 threshold
thr5_df <- data.frame(x = 5, y = y_at_5)

# ---- Main plot ----
p_main <- ggplot(df, aes(x, y)) +
  # Focus region 0-5 (light blue)
  annotate("rect", xmin = 0, xmax = 5, ymin = 0, ymax = 1,
           fill = "lightblue", alpha = 0.25) +
  geom_line(linewidth = 1.1) +

  # Threshold lines (dashed) only within shaded area
  # Horizontal (y = thr_y) clipped to x in [0,5]
  geom_segment(data = hseg_df,
               aes(x = 0, xend = 5, y = y, yend = y),
               inherit.aes = FALSE,
               linetype = "dashed", linewidth = 0.4, alpha = 0.6) +
  # Vertical (x = thr) clipped to y in [0,1] which matches the shaded y-span
  geom_segment(data = vseg_df,
               aes(x = x, xend = x, y = 0, yend = 1),
               inherit.aes = FALSE,
               linetype = "dashed", linewidth = 0.4, alpha = 0.6) +

  # Add x=5 threshold (vertical + horizontal within shaded area)
  geom_segment(data = thr5_df,
               aes(x = 5, xend = 5, y = 0, yend = 1),
               inherit.aes = FALSE,
               linetype = "dashed", linewidth = 0.5, alpha = 0.7) +
  geom_segment(data = thr5_df,
               aes(x = 0, xend = 5, y = y, yend = y),
               inherit.aes = FALSE,
               linetype = "dashed", linewidth = 0.5, alpha = 0.7) +

  # Points & labels at thresholds 1–4 and at 5
  geom_point(data = data.frame(x = thr, y = thr_y), aes(x, y), size = 2) +
  geom_point(data = thr5_df, aes(x, y), size = 2) +
  geom_text(data = data.frame(x = thr, y = thr_y),
            aes(x = x + 0.35, y = y - 0.05, label = x),
            size = 8) +
  geom_text(data = thr5_df,
            aes(x = x + 0.35, y = y - 0.05, label = x),
            size = 8) +

  scale_x_continuous(expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0))) +
  coord_cartesian(xlim = c(0, 40.8), ylim = c(0, 1.03)) +
  theme_minimal(base_family = "Arial") +
  theme(
    text = element_text(family = "Arial"),
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    # Increased axis label and tick sizes
    axis.title.x = element_text(size = 15, color = "black"),
    axis.title.y = element_text(size = 15, color = "black"),
    axis.text.x  = element_text(size = 15, color = "black"),
    axis.text.y  = element_text(size = 15, color = "black")
  ) +
  labs(x = "Original SMADI (0-40)", y = "Transformed value (0-1)")

# ---- Zoomed inset (0–5) ----
p_zoom <- ggplot(data.frame(x = seq(0, 5, length.out = 400)),
                 aes(x = x, y = log(x + 1, base = 40))) +
  # Ensure opaque white background first so main plot doesn't show through
  theme_minimal(base_family = "Arial") +
  theme(
    text = element_text(family = "Arial"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    panel.border     = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.line        = element_line(color = "black"),
    # Show y-axis labels/ticks
    axis.text.y  = element_text(size = 15, color = "black"),
    axis.ticks.y = element_line(color = "black"),
    axis.text.x  = element_text(size = 15, color = "black"),
    axis.ticks.x = element_line(color = "black"),
    panel.grid.major = element_line(color = "grey75", linewidth = 0.3, linetype = "dashed"),
    panel.grid.minor = element_blank(),
    plot.margin = margin(0, 0, 0, 0)
  ) +
  # Add the light-blue shaded band to match main plot
  annotate("rect", fill = "lightblue", xmin = 0, xmax = 5, ymin = 0, ymax = 1, alpha = 0.25) +
  geom_line(linewidth = 1.1) +
  labs(x = NULL, y = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0))) +
  coord_cartesian(xlim = c(0, 5.15), ylim = c(0, y_at_5 * 1.05))

# Convert zoom plot to a grob
g_zoom <- ggplotGrob(p_zoom)

# ---- Place inset on main figure ----
# Bottom-left stays at (20, 0.2); size enlarged as before
x_inset_left   <- 20
x_inset_right  <- 38
y_inset_bottom <- 0.20
y_inset_top    <- 0.75

p_final <- p_main +
  annotation_custom(
    grob = g_zoom,
    xmin = x_inset_left, xmax = x_inset_right,
    ymin = y_inset_bottom, ymax = y_inset_top
  )

ggsave("/g/data/ym05/agri_drought/figures/smadi_logScaling_illu.png",
       p_final, width = 9, height = 6, bg = "white")
