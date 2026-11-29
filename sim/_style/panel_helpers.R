# Panel builders for the 4-metric sweep figures (PIP / CS size / Coverage / FDP).
# Depends on method_palette.R + fig_theme.R.
#
# Typical use in compare_methods_<sweep>_final.R:
#
#   STYLE_DIR <- "/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/style"
#   source(file.path(STYLE_DIR, "method_palette.R"))
#   source(file.path(STYLE_DIR, "fig_theme.R"))
#   source(file.path(STYLE_DIR, "panel_helpers.R"))
#
#   p1 <- plot_pip_panel(output_dir, sweep_tag, x_var, x_label)
#   p2 <- plot_cs_size_panel(output_dir, sweep_tag, x_var, x_label)
#   p3 <- plot_calibration_panel(output_dir, sweep_tag, x_var, x_label)
#   p4 <- plot_fdp_panel(output_dir, sweep_tag, x_var, x_label)
#   combine_4panel(p1, p2, p3, p4, out_path, panel_dir)

library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)

.pip_cols <- c("Gene", "locus", "N", "L", "k", "c", "rho_g", "rho_y",
               "h2g", "seed", "SNP_index",
               "scfm", "susie", "cafeh", "mv_susie")

.cs_size_cols <- c("CSIndex", "scfm", "susie", "cafeh", "mv_susie",
                   "Gene", "locus", "N", "L", "k", "c", "rho_g", "rho_y",
                   "h2g", "seed")

.acc_cols <- c("Method", "Gene", "locus", "N", "L", "k", "c",
               "rho_g", "rho_y", "h2g", "seed", "accuracy")

.fdp_cols <- c("Method", "Gene", "locus", "N", "L", "k", "c",
               "rho_g", "rho_y", "h2g", "seed",
               "n_cs_retained", "n_cs_true", "fdp")

.summarise_mean_ci <- function(df, x_var, value_col) {
  df %>%
    group_by(.data[[x_var]], method) %>%
    summarise(
      mean  = mean(.data[[value_col]], na.rm = TRUE),
      se    = sd(.data[[value_col]], na.rm = TRUE) / sqrt(n()),
      lower = mean - 1.96 * se,
      upper = mean + 1.96 * se,
      .groups = "drop"
    )
}

.load_wide <- function(tsv, col_names) {
  res <- read.delim(tsv, header = FALSE, stringsAsFactors = FALSE)
  colnames(res) <- col_names
  res %>%
    pivot_longer(cols = all_of(method_levels),
                 names_to = "method", values_to = "value") %>%
    mutate(method = factor(method, levels = method_levels))
}

.load_long <- function(tsv, col_names, method_col = "Method") {
  res <- read.delim(tsv, header = FALSE, stringsAsFactors = FALSE)
  colnames(res) <- col_names
  res %>% mutate(method = factor(.data[[method_col]], levels = method_levels))
}

plot_metric_panel <- function(summary_df, x_var, y_label, x_label,
                              y_lim = NULL, hline = NULL,
                              dodge_width = 0.5) {
  # MASTER §9.2 (2026-05-04 reformat): the 2 × 2 grid shrinks per-panel
  # area vs the previous 1 × 4 layout, so reduce point/errorbar weight and
  # drop base_size to 13 to keep axis text legible without crowding ticks.
  dodge <- position_dodge(width = dodge_width)
  p <- ggplot(summary_df,
              aes(x = factor(.data[[x_var]]), y = mean,
                  color = method, group = method)) +
    geom_point(size = 5, shape = 18, position = dodge) +
    geom_errorbar(aes(ymin = lower, ymax = upper),
                  linewidth = 0.8, width = 0.3, position = dodge) +
    fig_scale_color() +
    labs(title = NULL, x = x_label, y = y_label, color = "Method") +
    fig_theme(base_size = 13)
  if (!is.null(y_lim)) p <- p + ylim(y_lim)
  if (!is.null(hline)) {
    p <- p + geom_hline(yintercept = hline,
                        linetype = "dashed", color = "grey50")
  }
  p
}

plot_pip_panel <- function(output_dir, sweep_tag, x_var, x_label) {
  tsv <- file.path(output_dir,
                   paste0(sweep_tag, "_allgenes_sim_results_pip.tsv"))
  df  <- .load_wide(tsv, .pip_cols)
  summary_df <- .summarise_mean_ci(df, x_var, "value")
  plot_metric_panel(summary_df, x_var,
                    y_label = "PIP",
                    x_label = x_label,
                    y_lim = c(0, 1))
}

plot_cs_size_panel <- function(output_dir, sweep_tag, x_var, x_label) {
  tsv <- file.path(output_dir,
                   paste0(sweep_tag, "_allgenes_sim_results_cs_size.tsv"))
  df  <- .load_wide(tsv, .cs_size_cols) %>% filter(value > 0)
  summary_df <- .summarise_mean_ci(df, x_var, "value")
  plot_metric_panel(summary_df, x_var,
                    y_label = "CS size",
                    x_label = x_label)
}

plot_calibration_panel <- function(output_dir, sweep_tag, x_var, x_label) {
  tsv <- file.path(output_dir,
                   paste0(sweep_tag, "_allgenes_sim_results_acc.tsv"))
  df  <- .load_long(tsv, .acc_cols)
  summary_df <- .summarise_mean_ci(df, x_var, "accuracy")
  plot_metric_panel(summary_df, x_var,
                    y_label = "CS coverage",   # Figure 2/3 vocabulary (advisor feedback 2026-11-03)
                    x_label = x_label,
                    y_lim = c(0, 1))
}

plot_fdp_panel <- function(output_dir, sweep_tag, x_var, x_label,
                           fdp_hline = 0.10) {
  tsv <- file.path(output_dir,
                   paste0(sweep_tag, "_allgenes_sim_results_fdp.tsv"))
  df  <- .load_long(tsv, .fdp_cols)
  summary_df <- .summarise_mean_ci(df, x_var, "fdp")
  plot_metric_panel(summary_df, x_var,
                    y_label = "CS FDR",        # Figure 2/3 vocabulary (advisor feedback 2026-11-03)
                    x_label = x_label,
                    y_lim = c(0, 1),
                    hline = fdp_hline)
}

combine_4panel <- function(p1, p2, p3, p4, out_path,
                           panel_dir = NULL,
                           width_cm = 16, height_cm = 16, dpi = 600) {
  # MASTER §9.1 / §9.5 (2026-05-04 reformat): 2 × 2 grid, illustration is
  # now produced separately (no §9.6 magick combiner). Panel placement:
  # PIP top-left, CS size top-right, Coverage bottom-left, FDP bottom-right.
  legend <- get_legend(
    p1 + theme(
      legend.position   = "bottom",
      legend.direction  = "horizontal",
      legend.box.margin = margin(0, 0, 0, 0)
    )
  )
  strip_legend <- function(p) p + theme(legend.position = "none")
  plots_combined <- plot_grid(
    strip_legend(p1), strip_legend(p2),
    strip_legend(p3), strip_legend(p4),
    nrow = 2, ncol = 2, align = "hv"
  )
  final_plot <- plot_grid(plots_combined, legend,
                          ncol = 1, rel_heights = c(1, 0.1))
  final_plot <- ggdraw() +
    draw_plot(final_plot) +
    theme(plot.background = element_rect(fill = "white", color = NA))

  ggsave(out_path, final_plot,
         width = width_cm, height = height_cm, units = "cm", dpi = dpi)

  if (!is.null(panel_dir)) {
    dir.create(panel_dir, showWarnings = FALSE, recursive = TRUE)
    ggsave(file.path(panel_dir, "panel1_pip.png"),      p1,
           width = 8, height = 8, units = "cm", dpi = 300)
    ggsave(file.path(panel_dir, "panel2_cs_size.png"),  p2,
           width = 8, height = 8, units = "cm", dpi = 300)
    ggsave(file.path(panel_dir, "panel3_coverage.png"), p3,
           width = 8, height = 8, units = "cm", dpi = 300)
    ggsave(file.path(panel_dir, "panel4_fdp.png"),      p4,
           width = 8, height = 8, units = "cm", dpi = 300)
  }

  invisible(final_plot)
}

combine_6panel <- function(plots, out_path,
                           panel_dir = NULL, panel_names = NULL,
                           nrow = 2, ncol = 3,
                           width_cm = 24, height_cm = 16, dpi = 600) {
  # 2 x 3 sibling of combine_4panel: same shared bottom legend, white
  # background, square panels. `plots` is a length-6 list filled row-wise.
  legend <- get_legend(
    plots[[1]] + theme(
      legend.position   = "bottom",
      legend.direction  = "horizontal",
      legend.box.margin = margin(0, 0, 0, 0)
    )
  )
  stripped <- lapply(plots, function(p) p + theme(legend.position = "none"))
  plots_combined <- plot_grid(plotlist = stripped,
                              nrow = nrow, ncol = ncol, align = "hv")
  final_plot <- plot_grid(plots_combined, legend,
                          ncol = 1, rel_heights = c(1, 0.1))
  final_plot <- ggdraw() +
    draw_plot(final_plot) +
    theme(plot.background = element_rect(fill = "white", color = NA))

  ggsave(out_path, final_plot,
         width = width_cm, height = height_cm, units = "cm", dpi = dpi)

  if (!is.null(panel_dir)) {
    dir.create(panel_dir, showWarnings = FALSE, recursive = TRUE)
    if (is.null(panel_names)) {
      panel_names <- paste0("panel", seq_along(plots))
    }
    for (i in seq_along(plots)) {
      ggsave(file.path(panel_dir, paste0(panel_names[i], ".png")), plots[[i]],
             width = 8, height = 8, units = "cm", dpi = 300)
    }
  }

  invisible(final_plot)
}
