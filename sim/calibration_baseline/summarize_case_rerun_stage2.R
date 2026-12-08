#!/usr/bin/env Rscript
# CASE rerun stage 2 (docs/sim_case_rerun.md) -- bin the 200-gene CASE PIPs
# obtained with the paper's null-SNP V and compare them with the production
# CASE run and the other four methods. Same binning as
# plot_calibration_canonical.R. Working figure only; nothing is promoted.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
})

base_dir    <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
prod_dir    <- file.path(base_dir, "results/sim_calibration_baseline")
results_dir <- file.path(prod_dir, "case_diagnostics")
output_dir  <- file.path(base_dir, "output/sim_calibration_baseline/case_diagnostics")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

pips_path    <- file.path(results_dir, "case_rerun_stage2_pips.tsv")
summary_path <- file.path(results_dir, "case_rerun_stage2_summary.tsv")
prod_path    <- file.path(prod_dir, "per_snp_pip_long.tsv")
stopifnot(file.exists(pips_path), file.exists(summary_path), file.exists(prod_path))

pips <- read_tsv(pips_path, show_col_types = FALSE,
                 col_types = cols(sig_thres = col_character()))
runs <- read_tsv(summary_path, show_col_types = FALSE,
                 col_types = cols(sig_thres = col_character()))
prod <- read_tsv(prod_path, show_col_types = FALSE,
                 col_select = c(Gene, SNP_index, is_causal, method, pip)) %>%
  filter(method != "case_strict")

series_levels <- c("scfm", "mv_susie", "cafeh", "susie",
                   "case", "case_null_joint", "case_null_max")
series_labels <- c(scfm = "scFM", mv_susie = "mvSuSiE", cafeh = "CAFEH", susie = "SuSiE",
                   case = "CASE, correlation of all z-scores",
                   case_null_joint = "CASE, null-variant correlation, joint",
                   case_null_max = "CASE, null-variant correlation, maximum")
series_colors <- c(scfm = "#FF6B6B", mv_susie = "#4ECDC4", cafeh = "#96CEB4",
                   susie = "#45B7D1", case = "#E69F00",
                   case_null_joint = "#B87400", case_null_max = "#7A4D00")

new_long <- pips %>%
  select(Gene, SNP_index, is_causal,
         case_null_joint = pip_joint, case_null_max = pip_max) %>%
  pivot_longer(c(case_null_joint, case_null_max), names_to = "method", values_to = "pip")

all_long <- bind_rows(prod, new_long)

# Wilson 95% score interval, as in plot_calibration_canonical.R.
wilson <- function(n_causal, n, z = qnorm(0.975)) {
  p_hat <- n_causal / pmax(n, 1L)
  z2 <- z^2
  centre <- (p_hat + z2 / (2 * n)) / (1 + z2 / n)
  half   <- (z * sqrt(p_hat * (1 - p_hat) / n + z2 / (4 * n^2))) / (1 + z2 / n)
  tibble::tibble(ci_lo = pmax(0, centre - half),
                 ci_hi = pmin(1, centre + half))
}

n_bins <- 20
bins_df <- all_long %>%
  mutate(bin = pmin(floor(pip * n_bins) + 1L, n_bins)) %>%
  group_by(method, bin) %>%
  summarise(mean_pip = mean(pip),
            n        = dplyr::n(),
            n_causal = sum(is_causal),
            obs_freq = n_causal / n,
            .groups  = "drop") %>%
  bind_cols(., wilson(.$n_causal, .$n)) %>%
  filter(n > 0)
write_tsv(bins_df, file.path(results_dir, "case_rerun_stage2_bins.tsv"))

method_summary <- all_long %>%
  group_by(method) %>%
  summarise(n_genes            = n_distinct(Gene),
            n_snps             = dplyr::n(),
            n_causal_total     = sum(is_causal),
            total_pip_per_gene = sum(pip) / n_distinct(Gene),
            n_null_gt0.9       = sum(pip > 0.9 & is_causal == 0),
            n_gt0.5            = sum(pip > 0.5),
            causal_gt0.5       = sum(pip > 0.5 & is_causal == 1),
            precision_gt0.5    = causal_gt0.5 / max(n_gt0.5, 1),
            top_bin_n          = sum(pip >= 0.95),
            top_bin_causal     = sum(pip >= 0.95 & is_causal == 1),
            top_bin_obs_freq   = top_bin_causal / max(top_bin_n, 1),
            .groups = "drop") %>%
  mutate(method = factor(method, levels = series_levels)) %>%
  arrange(method)
write_tsv(method_summary, file.path(results_dir, "case_rerun_stage2_method_summary.tsv"))

run_summary <- runs %>%
  summarise(n_genes              = dplyr::n(),
            n_v_fallback         = sum(v_fallback),
            n_genes_no_prior     = sum(n_patterns == 0),
            n_genes_all_shared   = sum(has_all_shared),
            mean_v_offdiag       = mean(v_offdiag_mean),
            mean_v_offdiag_corz  = mean(v_offdiag_mean_corz),
            mean_v_offdiag_pheno = mean(v_offdiag_mean_pheno),
            mean_expected_causal = mean(expected_causal),
            median_time_sec      = median(time_sec),
            max_time_sec         = max(time_sec))
write_tsv(run_summary, file.path(results_dir, "case_rerun_stage2_run_summary.tsv"))

plot_df <- bins_df %>%
  mutate(method = factor(method, levels = series_levels,
                         labels = series_labels[series_levels]))

p <- ggplot(plot_df, aes(x = mean_pip, y = obs_freq, color = method)) +
  geom_abline(slope = 1, intercept = 0, color = "red", linewidth = 0.6) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0) +
  geom_point(size = 2.5) +
  facet_wrap(~ method, ncol = 2, axes = "all_x",
             labeller = label_wrap_gen(width = 24)) +
  scale_color_manual(values = setNames(series_colors[series_levels],
                                       series_labels[series_levels])) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  coord_fixed() +
  labs(x = "Mean posterior inclusion probability", y = "Observed frequency causal") +
  theme_classic(base_size = 12) +
  theme(panel.border     = element_rect(color = "black", fill = NA),
        aspect.ratio     = 1,
        panel.spacing.x  = grid::unit(1.2, "lines"),
        panel.spacing.y  = grid::unit(0.8, "lines"),
        legend.position  = "none",
        strip.background = element_rect(fill = NA, color = NA),
        strip.text       = element_text(face = "bold", size = 10))

png_path <- file.path(output_dir, "case_rerun_stage2_calibration.png")
ggsave(png_path, p, width = 16, height = 32, units = "cm", dpi = 300)

message(sprintf("Wrote %s", file.path(results_dir, "case_rerun_stage2_bins.tsv")))
message(sprintf("Wrote %s", file.path(results_dir, "case_rerun_stage2_method_summary.tsv")))
message(sprintf("Wrote %s", file.path(results_dir, "case_rerun_stage2_run_summary.tsv")))
message(sprintf("Wrote %s", png_path))
