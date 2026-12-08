#!/usr/bin/env Rscript
# Stage 4, UPDATED scoring (docs/sim_case_rerun.md) -- alternative to
# plot_calibration_canonical.R awaiting sign-off. Same binning, layout and
# palette; three methods change their per-SNP PIP:
#   CASE   V from null SNPs (the paper's estimator), maximum over cell types
#   SuSiE  maximum over cell types
#   CAFEH  CAFEH's own per-variant PIP, get_pip()
# scFM and mvSuSiE are unchanged. Writes new files; the existing figure and
# bin table are not touched.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(readr)
})

style_dir <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style"
source(file.path(style_dir, "method_palette.R"))
source(file.path(style_dir, "fig_theme.R"))
source(file.path(style_dir, "faceted_with_case.R"))

results_dir <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/results/sim_calibration_baseline"
diag_dir    <- file.path(results_dir, "case_diagnostics")
output_dir  <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/sim_calibration_baseline"

bins_path <- file.path(results_dir, "pip_calibration_per_method_updated.tsv")
png_path  <- file.path(output_dir, "pip_calibration_canonical_baseline_updated.png")

joint_models <- read_tsv(file.path(results_dir, "per_snp_pip_long.tsv"),
                         show_col_types = FALSE,
                         col_select = c(Gene, SNP_index, is_causal, method, pip)) %>%
  filter(method %in% c("scfm", "mv_susie"))

pip_defs <- read_tsv(file.path(diag_dir, "pip_defs_all.tsv"), show_col_types = FALSE,
                     col_select = c(Gene, SNP_index, is_causal, susie_max, cafeh_native))
case_new <- read_tsv(file.path(diag_dir, "case_rerun_stage2_pips.tsv"),
                     show_col_types = FALSE,
                     col_select = c(Gene, SNP_index, is_causal, pip_max))

per_snp <- bind_rows(
  joint_models,
  pip_defs %>% transmute(Gene, SNP_index, is_causal, method = "susie", pip = susie_max),
  pip_defs %>% transmute(Gene, SNP_index, is_causal, method = "cafeh", pip = cafeh_native),
  case_new %>% transmute(Gene, SNP_index, is_causal, method = "case", pip = pip_max)
)
stopifnot(all(table(per_snp$method) == 590484))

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
bins_df <- per_snp %>%
  mutate(bin = pmin(floor(pip * n_bins) + 1L, n_bins)) %>%
  group_by(method, bin) %>%
  summarise(mean_pip  = mean(pip),
            n         = dplyr::n(),
            n_causal  = sum(is_causal),
            obs_freq  = n_causal / n,
            .groups   = "drop") %>%
  bind_cols(., wilson(.$n_causal, .$n)) %>%
  filter(n > 0)

write_tsv(bins_df, bins_path)
message(sprintf("Wrote bin TSV: %s (%d rows)", bins_path, nrow(bins_df)))

method_summary <- per_snp %>%
  group_by(method) %>%
  summarise(total_pip_per_gene = sum(pip) / n_distinct(Gene),
            n_null_gt0.9       = sum(pip > 0.9 & is_causal == 0),
            causal_gt0.5       = sum(pip > 0.5 & is_causal == 1),
            precision_gt0.5    = causal_gt0.5 / max(sum(pip > 0.5), 1),
            top_bin_n          = sum(pip >= 0.95),
            top_bin_obs_freq   = sum(pip >= 0.95 & is_causal == 1) / max(top_bin_n, 1),
            .groups = "drop")
write_tsv(method_summary, file.path(results_dir, "pip_calibration_method_summary_updated.tsv"))
print(as.data.frame(method_summary))

bins_df$method <- factor(bins_df$method,
                         levels = case_levels,
                         labels = case_labels[case_levels])

p <- ggplot(bins_df, aes(x = mean_pip, y = obs_freq, color = method)) +
  geom_abline(slope = 1, intercept = 0, color = "red", linewidth = 0.6) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0) +
  geom_point(size = 2.2) +
  facet_wrap(~ method, ncol = 3, axes = "all_x") +
  scale_color_manual(values = setNames(case_colors[case_levels],
                                       case_labels[case_levels])) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  coord_fixed() +
  labs(x = "Mean PIP", y = "Observed frequency causal") +
  theme_classic(base_size = 10) +
  theme(
    panel.border    = element_rect(color = "black", fill = NA),
    aspect.ratio    = 1,
    panel.spacing.x = grid::unit(1.2, "lines"),
    panel.spacing.y = grid::unit(0.8, "lines"),
    legend.position = "none",
    strip.background = element_rect(fill = NA, color = NA),
    strip.text       = element_text(face = "bold", size = 10)
  )

# 3 + 2 square panels in chronological order (SuSiE, CAFEH, mvSuSiE / CASE,
# scFM), rendered at the Cell Press full-page width (17.4 cm) so base_size 10
# is the printed size (MASTER section 9.2.2).
ggsave(png_path, p, width = 17.4, height = 12.5, units = "cm", dpi = 600)
message(sprintf("Wrote PNG: %s", png_path))
