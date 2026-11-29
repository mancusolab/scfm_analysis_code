# CASE-aware panel builders for the EXPLORATORY 5-method sweep figures.
#
# Parallel to panel_helpers.R but adds CASE (summary-stats multi-trait) as a 5th
# method. Reads the canonical 4-method aggregates AND the *_case_* aggregates
# produced by concat_CASE_sweep_<X>_final.sh, binds them, and renders the same
# 2x2 layout (PIP / CS size / Coverage / FDP) with an extended palette.
#
# Deliberately a SEPARATE file: it does NOT modify panel_helpers.R or the
# canonical 4-method figures. Output goes to sim_<sweep_tag>_with_case.png.
#
# Typical use in compare_methods_<sweep>_final_with_case.R:
#   source("method_palette.R"); source("fig_theme.R")
#   source("panel_helpers.R"); source("panel_helpers_with_case.R")
#   p1 <- plot_pip_panel_case(output_dir, sweep_tag, x_var, x_label)
#   ... combine_4panel(p1,p2,p3,p4, out_path, panel_dir)
#
# x_transform: optional fn applied to the raw x_var column to build the axis
# value (e.g. parse a "[0.05, ...]" h2g string into a scalar). Default identity.

library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
source("/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style/locked_scoring.R")  # locked scoring 2026-09-28 (MASTER §9.1)

# --- extended palette (canonical 4 + CASE orange, colorblind-safe) ---
# case_levels / case_colors / case_labels come from method_palette.R
# (chronological order SuSiE, CAFEH, mvSuSiE, CASE, scFM; 2026-10-09).
fig_scale_color_case <- function() scale_color_manual(values = case_colors,
                                                      labels = case_labels)

# CASE aggregate column layouts (generic across sweeps; set by the runner).
.case_pip_cols <- c("Gene", "locus", "N", "L", "k", "c", "rho_g", "rho_y",
                    "h2g", "seed", "SNP_index", "value")
.case_cs_cols  <- c("CSIndex", "value", "Gene", "locus", "N", "L", "k", "c",
                    "rho_g", "rho_y", "h2g", "seed")
.case_acc_cols <- c("Method", "Gene", "locus", "N", "L", "k", "c",
                    "rho_g", "rho_y", "h2g", "seed", "accuracy")
.case_fdp_cols <- c("Method", "Gene", "locus", "N", "L", "k", "c",
                    "rho_g", "rho_y", "h2g", "seed",
                    "n_cs_retained", "n_cs_true", "fdp")

.read_case <- function(output_dir, sweep_tag, metric, col_names) {
  tsv <- file.path(output_dir,
                   paste0(sweep_tag, "_allgenes_sim_results_case_", metric, ".tsv"))
  res <- read.delim(tsv, header = FALSE, stringsAsFactors = FALSE)
  colnames(res) <- col_names
  res
}

.summarise_case <- function(df, xcol, value_col) {
  df %>%
    group_by(.data[[xcol]], method) %>%
    summarise(
      mean  = mean(.data[[value_col]], na.rm = TRUE),
      se    = sd(.data[[value_col]], na.rm = TRUE) / sqrt(n()),
      lower = mean - 1.96 * se,
      upper = mean + 1.96 * se,
      .groups = "drop"
    ) %>%
    rename(xval = .data[[xcol]])
}

.panel_case <- function(summary_df, y_label, x_label, y_lim = NULL,
                        hline = NULL, dodge_width = 0.5) {
  dodge <- position_dodge(width = dodge_width)
  p <- ggplot(summary_df,
              aes(x = factor(xval), y = mean, color = method, group = method)) +
    geom_point(size = 5, shape = 18, position = dodge) +
    geom_errorbar(aes(ymin = lower, ymax = upper),
                  linewidth = 0.8, width = 0.3, position = dodge) +
    fig_scale_color_case() +
    labs(title = NULL, x = x_label, y = y_label, color = "Method") +
    fig_theme(base_size = 13)
  if (!is.null(y_lim)) p <- p + ylim(y_lim)
  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline,
                                           linetype = "dashed", color = "grey50")
  p
}

plot_pip_panel_case <- function(output_dir, sweep_tag, x_var, x_label,
                                x_transform = identity) {
  base <- read.delim(file.path(output_dir,
            paste0(sweep_tag, "_allgenes_sim_results_pip.tsv")),
            header = FALSE, stringsAsFactors = FALSE)
  colnames(base) <- .pip_cols
  base_long <- base %>%
    pivot_longer(all_of(method_levels), names_to = "method", values_to = "value") %>%
    locked_pip(output_dir, sweep_tag)      # SuSiE max PIP, CAFEH get_pip()
  case <- .read_case(output_dir, sweep_tag, "pip", .case_pip_cols)
  case$method <- "case"
  comb <- bind_rows(base_long[, c(x_var, "method", "value")],
                    case[, c(x_var, "method", "value")]) %>%
    mutate(method = factor(method, levels = case_levels),
           xcol = x_transform(.data[[x_var]]))
  .panel_case(.summarise_case(comb, "xcol", "value"),
              y_label = "PIP", x_label = x_label, y_lim = c(0, 1))
}

plot_cs_size_panel_case <- function(output_dir, sweep_tag, x_var, x_label,
                                    x_transform = identity) {
  base <- read.delim(file.path(output_dir,
            paste0(sweep_tag, "_allgenes_sim_results_cs_size.tsv")),
            header = FALSE, stringsAsFactors = FALSE)
  colnames(base) <- .cs_size_cols
  base_long <- base %>%
    pivot_longer(all_of(method_levels), names_to = "method", values_to = "value") %>%
    locked_cs_size(output_dir, sweep_tag)  # SuSiE union per signal
  case <- .read_case(output_dir, sweep_tag, "cs_size", .case_cs_cols)
  case$method <- "case"
  comb <- bind_rows(base_long[, c(x_var, "method", "value")],
                    case[, c(x_var, "method", "value")]) %>%
    filter(value > 0) %>%
    mutate(method = factor(method, levels = case_levels),
           xcol = x_transform(.data[[x_var]]))
  .panel_case(.summarise_case(comb, "xcol", "value"),
              y_label = "CS size", x_label = x_label)
}

plot_calibration_panel_case <- function(output_dir, sweep_tag, x_var, x_label,
                                        x_transform = identity) {
  base <- read.delim(file.path(output_dir,
            paste0(sweep_tag, "_allgenes_sim_results_acc.tsv")),
            header = FALSE, stringsAsFactors = FALSE)
  colnames(base) <- .acc_cols
  case <- .read_case(output_dir, sweep_tag, "acc", .case_acc_cols)
  comb <- bind_rows(base, case) %>%
    transmute(method = Method, value = accuracy, xraw = .data[[x_var]]) %>%
    mutate(method = factor(method, levels = case_levels),
           xcol = x_transform(xraw))
  .panel_case(.summarise_case(comb, "xcol", "value"),
              y_label = "CS coverage", x_label = x_label, y_lim = c(0, 1))  # Figure 2/3 vocabulary (advisor feedback 2026-11-03)
}

# fdr_per_signal: TRUE scores SuSiE and CASE credible-set FDR per SIGNAL
# (locked_cs_fdr in locked_scoring.R; user decision 2026-09-30, applied to the
# supplementary all-shared sweeps 2026-10-25) and requires
# <tag>_allgenes_sim_results_cs_size_signal.tsv. FALSE (default) keeps the
# per-cell-type-set count read straight from the fdp aggregates -- still the
# state of overspec_L, mixed-effects and cts_strength.
plot_fdp_panel_case <- function(output_dir, sweep_tag, x_var, x_label,
                                x_transform = identity, fdp_hline = 0.10,
                                fdr_per_signal = FALSE) {
  base <- read.delim(file.path(output_dir,
            paste0(sweep_tag, "_allgenes_sim_results_fdp.tsv")),
            header = FALSE, stringsAsFactors = FALSE)
  colnames(base) <- .fdp_cols
  case <- .read_case(output_dir, sweep_tag, "fdp", .case_fdp_cols)
  raw <- bind_rows(base, case)
  long <- if (isTRUE(fdr_per_signal)) {
    locked_cs_fdr(raw, output_dir, sweep_tag) %>%
      transmute(method, value, xraw = .data[[x_var]])
  } else {
    raw %>% transmute(method = Method, value = fdp, xraw = .data[[x_var]])
  }
  comb <- long %>%
    mutate(method = factor(method, levels = case_levels),
           xcol = x_transform(xraw))
  .panel_case(.summarise_case(comb, "xcol", "value"),
              y_label = "CS FDR", x_label = x_label, y_lim = c(0, 1),  # Figure 2/3 vocabulary (advisor feedback 2026-11-03)
              hline = fdp_hline)
}

# Cell type power panel for the supplementary all-shared sweeps (advisor
# feedback 2026-11-03, MASTER section 9.1). Reads the pre-aggregated
# results/sim_all_shared/celltype_power_by_<x_var>.tsv written by
# sim/all_shared/score_celltype_power_supp.py (mean +/- 95% CI per method x
# x_var; all-shared => every cell type causal, power = recovered / k, no-call =
# 0, the Figure 2 definition). Dashed reference at 1 as on Figure 2.
plot_ct_power_panel_case <- function(results_dir, x_var, x_label,
                                     x_transform = identity,
                                     power_hline = 1.0) {
  f <- file.path(results_dir, paste0("celltype_power_by_", x_var, ".tsv"))
  if (!file.exists(f)) stop("cell type power table missing: ", f,
                            " -- run score_celltype_power_supp.py first")
  ctp <- read.delim(f, stringsAsFactors = FALSE)
  summary_df <- ctp %>%
    transmute(xval   = x_transform(.data[[x_var]]),
              method = factor(method, levels = case_levels),
              mean   = mean_power,
              lower  = power_ci_lo,
              upper  = power_ci_hi) %>%
    arrange(xval, method)
  .panel_case(summary_df, y_label = "cell type power", x_label = x_label,
              y_lim = c(0, 1), hline = power_hline)
}
