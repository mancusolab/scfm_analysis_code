# MAIN-FIGURE 5-method sweep_k_final figure (Panel B): the canonical 4 methods
# (scFM / mvSuSiE / CAFEH / SuSiE) plus CASE (summary-stats multi-trait).
#
# FACETED design (mirrors partially_shared/sweep_c and the mixed-effects faceted
# figures, MASTER §9.1 decision 2026-06-27): all five metrics render as one
# facet_wrap, so each metric name sits in a grey strip on top of its panel
# (instead of a rotated y-axis title) and the x-axis is shared down each column.
# Layout (row-wise, nrow = 2):
#   row 1: PIP | CS size | CS coverage
#   row 2: CS FDR | cell type power | Runtime per gene
#
# The 5th panel (cell type power) comes from the ct_activity pipeline
# (run_ctact_{python,r}_sweep_k.sh -> score_celltype_power_sweep_k.py ->
# celltype_power_by_k.tsv). FDR-of-causal-cell-type is intentionally DROPPED for
# all-shared: every one of the k cell types is causal (c = k), so there are no
# null cell types and CT-FDR is 0/undefined by construction (MASTER §9.1).
#
# The 6th panel (Runtime per gene, seconds) comes from the dedicated per-method
# per-k timing run (timing/results/*.timing_baseline.tsv [scfm/susie/cafeh] +
# *.timing_mvsusie.tsv + case_timing.tsv). It is LINEAR seconds (facet_wrap
# cannot log-transform a single facet); CASE is ~30-60x slower than every other
# method and steepens with k, so it towers while the rest hug the axis -- which
# is the intended "CASE is super slow" reading.

library(dplyr)
library(tidyr)
library(ggplot2)

style_dir <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style"
source(file.path(style_dir, "method_palette.R"))   # method_levels/colors/labels (4)
source(file.path(style_dir, "fig_theme.R"))
source("/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style/locked_scoring.R")  # locked scoring 2026-09-28 (MASTER §9.1)

# --- extend palette with CASE (orange; colorblind-safe, distinct from the 4) ---
# case_levels / case_colors / case_labels come from method_palette.R
# (chronological order SuSiE, CAFEH, mvSuSiE, CASE, scFM; 2026-10-09).
fig_scale_color_case <- function() scale_color_manual(values = case_colors,
                                                      labels = case_labels)

output_dir <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/sim_all_shared"
ct_dir     <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/results/sim_all_shared"
rt_dir     <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/all_shared/sweep_k/timing/results"
sweep_tag  <- "sweep_k_final"
x_label    <- "Number of cell types"

base_meta <- c("Gene", "locus", "N", "L", "k", "c", "rho_g", "rho_y", "h2g", "seed")

# Metric strip labels in display order (row-wise across the 2 x 3 facet grid).
metric_levels <- c("PIP", "CS size", "CS coverage",
                   "CS FDR", "cell type power",
                   "Runtime per gene (s)")

rd  <- function(path, cols) {
  d <- read.delim(path, header = FALSE, stringsAsFactors = FALSE)
  colnames(d) <- cols
  d
}
agg  <- function(m) file.path(output_dir,
          paste0(sweep_tag, "_allgenes_sim_results_", m, ".tsv"))
cagg <- function(m) file.path(output_dir,
          paste0(sweep_tag, "_allgenes_sim_results_case_", m, ".tsv"))

# group by k; 95% normal CI of the per-replicate mean
summ <- function(df, metric) {
  df %>%
    group_by(k, method) %>%
    summarise(mean  = mean(value, na.rm = TRUE),
              se    = sd(value, na.rm = TRUE) / sqrt(n()),
              lower = mean - 1.96 * se,
              upper = mean + 1.96 * se, .groups = "drop") %>%
    transmute(k, method, mean, lower, upper, metric = metric)
}

methods4 <- c("scfm", "susie", "cafeh", "mv_susie")

# --- fine-mapping metrics (4-method wide + CASE) ----------------------------
pip <- bind_rows(
  rd(agg("pip"), c(base_meta, "SNP_index", methods4)) %>%
    pivot_longer(all_of(methods4), names_to = "method", values_to = "value") %>%
    locked_pip(output_dir, sweep_tag) %>%      # SuSiE max PIP, CAFEH get_pip()
    select(k, method, value),
  rd(cagg("pip"), c(base_meta, "SNP_index", "case")) %>%
    transmute(k, method = "case", value = case)
)
cs <- bind_rows(
  rd(agg("cs_size"), c("CSIndex", methods4, base_meta)) %>%
    pivot_longer(all_of(methods4), names_to = "method", values_to = "value") %>%
    locked_cs_size(output_dir, sweep_tag) %>%  # SuSiE union per signal
    select(k, method, value),
  rd(cagg("cs_size"), c("CSIndex", "case", base_meta)) %>%
    transmute(k, method = "case", value = case)
) %>% filter(value > 0)
cov <- bind_rows(
  rd(agg("acc"), c("Method", base_meta, "accuracy")) %>%
    transmute(k, method = Method, value = accuracy),
  rd(cagg("acc"), c("Method", base_meta, "accuracy")) %>%
    transmute(k, method = Method, value = accuracy)
)
fdp <- bind_rows(
  rd(agg("fdp"), c("Method", base_meta, "n_cs_retained", "n_cs_true", "fdp")) %>%
    transmute(k, method = Method, value = fdp),
  rd(cagg("fdp"), c("Method", base_meta, "n_cs_retained", "n_cs_true", "fdp")) %>%
    transmute(k, method = Method, value = fdp)
)

# --- cell-type-identifier Power (pre-aggregated by score_celltype_power_sweep_k.py) ---
ctp <- read.table(file.path(ct_dir, "celltype_power_by_k.tsv"),
                  sep = "\t", header = TRUE)
ct_pow <- ctp %>% transmute(k, method, mean = mean_power,
                            lower = power_ci_lo, upper = power_ci_hi,
                            metric = "cell type power")

# --- per-method per-k runtime (timing run; mean +/- 95% CI over 200 genes) ---
read_timing <- function(pattern) {
  files <- Sys.glob(file.path(rt_dir, pattern))
  if (length(files) == 0) return(NULL)
  do.call(rbind, lapply(files, function(f)
    tryCatch(read.table(f, sep = "\t", header = TRUE, stringsAsFactors = FALSE),
             error = function(e) NULL)))
}
rt_keep <- c("gene", "k", "method", "time_sec")
rt_raw <- bind_rows(
  read_timing("*.timing_baseline.tsv")[, rt_keep],   # scfm / susie / cafeh
  read_timing("*.timing_mvsusie.tsv")[, rt_keep],    # mv_susie
  read.table(file.path(rt_dir, "case_timing.tsv"), sep = "\t",
             header = TRUE, stringsAsFactors = FALSE)[, rt_keep]  # case
)
rt_raw <- rt_raw[is.finite(rt_raw$time_sec), ]
rt <- rt_raw %>%
  rename(value = time_sec) %>%
  summ("Runtime per gene (s)")

# --- one long summary table, faceted by metric -----------------------------
big <- bind_rows(
  summ(pip, "PIP"),
  summ(cs,  "CS size"),
  summ(cov, "CS coverage"),
  summ(fdp, "CS FDR"),
  ct_pow,
  rt
) %>%
  mutate(method = factor(method, levels = case_levels),
         metric = factor(metric, levels = metric_levels),
         k = factor(as.integer(k)))

# Per-facet y-range anchors (force 0-1 for the proportion metrics; CS size and
# Runtime keep their own auto scale) and dashed reference lines (FDP 0.10,
# power 1.0).
prop_metrics <- c("PIP", "CS coverage",
                  "CS FDR", "cell type power")
k_anchor <- factor(levels(big$k)[1], levels = levels(big$k))
blank_df <- data.frame(
  metric = factor(rep(prop_metrics, each = 2), levels = metric_levels),
  k = k_anchor,
  y = rep(c(0, 1), times = length(prop_metrics)))
hline_df <- data.frame(
  metric = factor(c("CS FDR", "cell type power"),
                  levels = metric_levels),
  yint = c(0.10, 1.0))

# Direction of "better" per metric, appended to the strip label:
# up arrow = higher is better, down arrow = lower is better.
metric_arrow <- c("PIP" = "\u2191", "CS size" = "\u2193", "CS coverage" = "\u2191",
                  "CS FDR" = "\u2193", "cell type power" = "\u2191",
                  "Runtime per gene (s)" = "\u2193")
arrow_labeller <- as_labeller(function(x)
  paste(vapply(x, function(v) paste(strwrap(v, width = 22), collapse = "\n"), ""),
        metric_arrow[x]))

dodge <- position_dodge(width = 0.6)
p <- ggplot(big, aes(x = k, y = mean, color = method, group = method)) +
  geom_hline(data = hline_df, aes(yintercept = yint),
             linetype = "dashed", color = "grey50") +
  geom_blank(data = blank_df, aes(x = k, y = y), inherit.aes = FALSE) +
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
ggsave(out_path, p, width = 24, height = 17, units = "cm", dpi = 600, bg = "white")
cat("Wrote", out_path, "\n")
