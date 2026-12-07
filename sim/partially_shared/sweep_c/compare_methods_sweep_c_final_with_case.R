# EXPLORATORY -> manuscript 5-method sweep_c_final figure: the canonical 4
# methods (scFM / mvSuSiE / CAFEH / SuSiE) plus CASE (summary-stats multi-trait).
#
# FACETED design (mirrors the mixed-effects faceted figure): all six metrics are
# rendered as one facet_wrap, so each metric name sits in a grey strip on top of
# its panel (instead of as a rotated y-axis title) and the x-axis is shared down
# each column (drawn once, at the bottom row). Layout (row-wise, nrow = 2):
#   row 1: PIP | CS size | CS coverage
#   row 2: CS FDR | cell type power | cell type FDR   (power 5th since 2026-10-18)
# Top row = fine-mapping metrics (sweep_c_final run); bottom row pairs the
# credible-set FDP with the cell-type-identifier metrics (membership grid,
# score_celltype_fdr.py). c = 1 is dropped from the CT metrics; both sources
# share c in {3, 5, 7} so the shared x-axis aligns.
# Since 2026-09-23 "cell type FDR" (mean_fdr) is scored PER CREDIBLE
# SET (MASTER §9.1); "cell type power" stays per gene.

library(dplyr)
library(tidyr)
library(ggplot2)

STYLE_DIR <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style"
source(file.path(STYLE_DIR, "method_palette.R"))
source(file.path(STYLE_DIR, "fig_theme.R"))
source(file.path(STYLE_DIR, "panel_helpers.R"))            # .pip_cols, .acc_cols, ...
source(file.path(STYLE_DIR, "panel_helpers_with_case.R"))  # case_* + .case_*_cols; sources locked_scoring.R

output_dir <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/sim_partially_shared"
ct_dir     <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/results/sim_celltype_membership"
sweep_tag  <- "sweep_c_final"
x_label    <- "Number of causal cell types"

# Metric strip labels in display order (row-wise across the 2 x 3 facet grid).
# Bottom row: cell type power is the 5th strip and cell type FDR the 6th
# (advisor, 2026-10-18; MASTER section 9.1) -- same 5th strip as Figure 2.
metric_levels <- c("PIP", "CS size", "CS coverage",
                   "CS FDR", "cell type power",
                   "cell type FDR")

rd   <- function(path, cols) {
  d <- read.delim(path, header = FALSE, stringsAsFactors = FALSE)
  colnames(d) <- cols
  d
}
agg  <- function(m) file.path(output_dir,
          paste0(sweep_tag, "_allgenes_sim_results_", m, ".tsv"))
cagg <- function(m) file.path(output_dir,
          paste0(sweep_tag, "_allgenes_sim_results_case_", m, ".tsv"))

summ <- function(df, metric) {
  df %>%
    group_by(c, method) %>%
    summarise(mean  = mean(value, na.rm = TRUE),
              se    = sd(value, na.rm = TRUE) / sqrt(n()),
              lower = mean - 1.96 * se,
              upper = mean + 1.96 * se, .groups = "drop") %>%
    transmute(c, method, mean, lower, upper, metric = metric)
}

# --- fine-mapping metrics (4-method wide + CASE) ----------------------------
method_levels_4 <- c("scfm", "susie", "cafeh", "mv_susie")
pip <- bind_rows(
  rd(agg("pip"), .pip_cols) %>%
    pivot_longer(all_of(method_levels_4),
                 names_to = "method", values_to = "value") %>%
    locked_pip(output_dir, sweep_tag) %>%      # SuSiE max PIP, CAFEH get_pip()
    select(c, method, value),
  rd(cagg("pip"), .case_pip_cols) %>% transmute(c, method = "case", value)
)
cs <- bind_rows(
  rd(agg("cs_size"), .cs_size_cols) %>%
    pivot_longer(all_of(method_levels_4), names_to = "method", values_to = "value") %>%
    locked_cs_size(output_dir, sweep_tag) %>%  # SuSiE union per signal
    select(c, method, value),
  rd(cagg("cs_size"), .case_cs_cols) %>% transmute(c, method = "case", value)
) %>% filter(value > 0)
cov <- bind_rows(
  rd(agg("acc"), .acc_cols) %>% transmute(c, method = Method, value = accuracy),
  rd(cagg("acc"), .case_acc_cols) %>% transmute(c, method = Method, value = accuracy)
)
fdp <- bind_rows(
  rd(agg("fdp"), .fdp_cols) %>% transmute(c, method = Method, value = fdp),
  rd(cagg("fdp"), .case_fdp_cols) %>% transmute(c, method = Method, value = fdp)
)

# --- cell-type-identifier metrics (pre-aggregated; drop c = 1) --------------
ct <- read.table(file.path(ct_dir, "celltype_fdr_by_c.tsv"),
                 sep = "\t", header = TRUE)
ct <- ct[ct$c != 1, ]
ct_fdr <- ct %>% transmute(c, method, mean = mean_fdr,
                           lower = fdr_ci_lo, upper = fdr_ci_hi,
                           metric = "cell type FDR")
ct_pow <- ct %>% transmute(c, method, mean = mean_power,
                           lower = power_ci_lo, upper = power_ci_hi,
                           metric = "cell type power")

# --- one long summary table, faceted by metric -----------------------------
big <- bind_rows(
  summ(pip, "PIP"),
  summ(cs,  "CS size"),
  summ(cov, "CS coverage"),
  summ(fdp, "CS FDR"),
  ct_fdr, ct_pow
) %>%
  mutate(method = factor(method, levels = case_levels),
         metric = factor(metric, levels = metric_levels),
         c = factor(as.integer(c)))

# Per-facet y-range anchors (force 0-1 for the proportion metrics; CS size auto)
# and dashed reference lines (FDP 0.10, power 1.0).
prop_metrics <- setdiff(metric_levels, "CS size")
blank_df <- data.frame(
  metric = factor(rep(prop_metrics, each = 2), levels = metric_levels),
  c = factor(3, levels = levels(big$c)),
  y = rep(c(0, 1), times = length(prop_metrics)))
hline_df <- data.frame(
  metric = factor(c("CS FDR", "cell type FDR",
                    "cell type power"), levels = metric_levels),
  yint = c(0.10, 0.10, 1.0))

# Direction of "better" per metric, appended to the strip label:
# up arrow = higher is better, down arrow = lower is better.
metric_arrow <- c("PIP" = "\u2191", "CS size" = "\u2193",
                  "CS coverage" = "\u2191",
                  "CS FDR" = "\u2193",
                  "cell type FDR" = "\u2193",
                  "cell type power" = "\u2191")
arrow_labeller <- as_labeller(function(x)
  paste(vapply(x, function(v) paste(strwrap(v, width = 22), collapse = "\n"), ""),
        metric_arrow[x]))

dodge <- position_dodge(width = 0.5)
p <- ggplot(big, aes(x = c, y = mean, color = method, group = method)) +
  geom_hline(data = hline_df, aes(yintercept = yint),
             linetype = "dashed", color = "grey50") +
  geom_blank(data = blank_df, aes(x = c, y = y), inherit.aes = FALSE) +
  geom_point(size = 4, shape = 18, position = dodge) +
  geom_errorbar(aes(ymin = lower, ymax = upper),
                linewidth = 0.8, width = 0.3, position = dodge) +
  facet_wrap(~ metric, nrow = 2, scales = "free_y",
             labeller = arrow_labeller) +
  fig_scale_color_case() +
  labs(title = NULL, x = x_label, y = NULL, color = "Method") +
  fig_theme(base_size = 13) +
  theme(legend.position = "bottom",
        legend.direction = "horizontal",
        strip.background = element_rect(fill = "grey92", color = NA),
        strip.text = element_text(size = 11))

out_path <- file.path(output_dir, paste0("sim_", sweep_tag, "_with_case.png"))
ggsave(out_path, p, width = 24, height = 17, units = "cm", dpi = 600,
       bg = "white")
cat("Wrote", out_path, "\n")
