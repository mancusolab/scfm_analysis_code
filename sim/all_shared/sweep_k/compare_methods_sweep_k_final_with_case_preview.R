# PREVIEW (not for promotion) -- CASE rerun, docs/sim_case_rerun.md.
# Fork of compare_methods_sweep_k_final_with_case.R with three scoring changes:
#   CASE   V from null SNPs (paper's estimator); PIP = maximum over cell types;
#          credible-set metrics recomputed from the new posterior.
#   SuSiE  PIP = maximum over cell types (credible sets unchanged).
#   CAFEH  PIP = CAFEH's own per-variant PIP, get_pip() (credible sets unchanged).
# The previous CASE run (V = cor(Z), joint PIP) is drawn in grey as
# "CASE, previous" for comparison. The cell-type strips and the runtime strip still come
# from the previous CASE run, so CASE appears there only as "CASE, previous".
# Writes sim_sweep_k_final_with_case_preview.png; promoted figures are untouched.
#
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

# --- extend palette with CASE (orange; colorblind-safe, distinct from the 4) ---
# order from method_palette.R (chronological, 2026-10-09); "CASE, previous"
# sits right after CASE.
case_levels <- append(case_levels, "case_prev", after = match("case", case_levels))
case_colors <- c(case_colors, case_prev = "#9A9A9A")
case_labels <- c(case_labels, case_prev = "CASE, previous")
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
# Previous-scoring CASE aggregates, archived 2026-09-28 before the production
# runners were switched (the live *_case_* files now hold the locked scoring).
cagg <- function(m) file.path(output_dir, "_previous_scoring_2026-09-28",
          paste0(sweep_tag, "_allgenes_sim_results_case_", m, ".tsv"))
nagg <- function(m) file.path(output_dir,
          paste0(sweep_tag, "_allgenes_sim_results_case_nullV_", m, ".tsv"))
pip_defs <- read.delim(file.path(output_dir,
          paste0(sweep_tag, "_allgenes_sim_results_pip_defs.tsv")),
          header = TRUE, stringsAsFactors = FALSE)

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
    select(k, scfm, mv_susie) %>%
    pivot_longer(c(scfm, mv_susie), names_to = "method", values_to = "value"),
  pip_defs %>% transmute(k, method = "susie", value = susie_max),
  pip_defs %>% transmute(k, method = "cafeh", value = cafeh_native),
  rd(nagg("pip"), c(base_meta, "SNP_index", "case", "case_joint")) %>%
    transmute(k, method = "case", value = case),
  rd(cagg("pip"), c(base_meta, "SNP_index", "case")) %>%
    transmute(k, method = "case_prev", value = case)
)
# Credible-set size. scFM / mvSuSiE / CAFEH report one set per signal and keep
# their values. SuSiE and CASE report sets per cell type, scored as the union
# per signal (score_cs_size_per_signal.py), replacing union / n_cell_types.
cs_signal <- read.delim(file.path(output_dir,
          paste0(sweep_tag, "_allgenes_sim_results_cs_size_signal.tsv")),
          header = TRUE, stringsAsFactors = FALSE)
joint3 <- c("scfm", "mv_susie", "cafeh")
cs <- bind_rows(
  rd(agg("cs_size"), c("CSIndex", methods4, base_meta)) %>%
    select(k, all_of(joint3)) %>%
    pivot_longer(all_of(joint3), names_to = "method", values_to = "value") %>%
    filter(value > 0),
  cs_signal %>% transmute(k, method, value = size_union)
)
cov <- bind_rows(
  rd(agg("acc"), c("Method", base_meta, "accuracy")) %>%
    transmute(k, method = Method, value = accuracy),
  rd(nagg("acc"), c("Method", base_meta, "accuracy")) %>%
    transmute(k, method = "case", value = accuracy),
  rd(cagg("acc"), c("Method", base_meta, "accuracy")) %>%
    transmute(k, method = "case_prev", value = accuracy)
)
# Credible-set FDR. scFM / mvSuSiE / CAFEH report one set per signal: false
# sets / sets, unchanged. SuSiE and CASE report sets per cell type; since
# 2026-09-30 they are scored per SIGNAL, the unit their credible-set size
# already uses: a signal is false when none of its sets holds a causal variant,
# value = false signals / signals, 0 when nothing is reported. Before, the
# count was per cell-type set pooled over cell types, which counts one shared
# true effect once per cell type (docs/sim_case_rerun.md, 2026-09-30).
stopifnot("has_causal" %in% names(cs_signal))
fdp_joint <- rd(agg("fdp"), c("Method", base_meta, "n_cs_retained", "n_cs_true", "fdp"))
runs <- fdp_joint %>% distinct(Gene, seed, k)
fdp_signal <- tidyr::crossing(runs, method = unique(cs_signal$method)) %>%
  left_join(cs_signal %>% group_by(Gene, seed, method) %>%
              summarise(value = mean(has_causal == 0), .groups = "drop"),
            by = c("Gene", "seed", "method")) %>%
  mutate(value = ifelse(is.na(value), 0, value))
fdp <- bind_rows(
  fdp_joint %>% filter(Method != "susie") %>% transmute(k, method = Method, value = fdp),
  fdp_signal %>% transmute(k, method, value)
)

# --- cell-type-identifier Power (pre-aggregated by score_celltype_power_sweep_k.py) ---
ctp <- read.table(file.path(ct_dir, "celltype_power_by_k.tsv"),
                  sep = "\t", header = TRUE)
ctp <- ctp %>% mutate(method = ifelse(method == "case", "case_prev", method))
ctp_new_path <- file.path(ct_dir, "celltype_power_by_k_case_nullV.tsv")
if (file.exists(ctp_new_path)) {
  ctp <- bind_rows(ctp, read.table(ctp_new_path, sep = "\t", header = TRUE))
}
ct_pow <- ctp %>%
  transmute(k, method, mean = mean_power,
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
rt_raw$method[rt_raw$method == "case"] <- "case_prev"
rt_raw <- bind_rows(rt_raw,
  read.table(file.path(rt_dir, "case_nullV_timing.tsv"), sep = "\t",
             header = TRUE, stringsAsFactors = FALSE)[, rt_keep])  # updated CASE
rt <- rt_raw %>%
  rename(value = time_sec) %>%
  summ("Runtime per gene (s)")

# --- one long summary table, faceted by metric -----------------------------
fm_summary <- bind_rows(summ(pip, "PIP"), summ(cs, "CS size"),
                        summ(cov, "CS coverage"), summ(fdp, "CS FDR"))
write.table(fm_summary, file.path(output_dir, paste0(sweep_tag, "_preview_summary.tsv")),
            sep = "\t", row.names = FALSE, quote = FALSE)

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

# CT_POWER_SPLIT=1 (exploratory, user 2026-11-04; same device as the Figure 3
# script) is the SPLIT (broken-axis) variant: the cell type power strip shows
# 0-0.5 below and 0.75-1.0 above, separated by a grey divider band. That strip's
# values are mapped piecewise-linearly onto display coordinates -1000..-999 (a
# range no other strip can reach -- Runtime is in positive seconds -- so the
# break / label functions can recognise the strip). Nothing may lie between 0.5
# and 0.75 (checked). Default (unset): 0-1 axis, as on the staged Figure 2.
ct_power_split <- Sys.getenv("CT_POWER_SPLIT", "0") == "1"
if (ct_power_split) {
  sp <- list(lo = c(0, 0.5), hi = c(0.75, 1.0), off = -1000, h_lo = 0.36, gap = 0.10)
  sp$h_hi <- 1 - sp$h_lo - sp$gap
  split_y <- function(v) ifelse(v <= mean(c(sp$lo[2], sp$hi[1])),
    sp$off + (v - sp$lo[1]) / diff(sp$lo) * sp$h_lo,
    sp$off + sp$h_lo + sp$gap + (v - sp$hi[1]) / diff(sp$hi) * sp$h_hi)
  is_ctp <- big$metric == "cell type power"
  vals <- unlist(big[is_ctp, c("mean", "lower", "upper")])
  stopifnot(!any(vals > sp$lo[2] & vals < sp$hi[1], na.rm = TRUE))
  for (v in c("mean", "lower", "upper")) big[[v]][is_ctp] <- split_y(big[[v]][is_ctp])
  blank_df$y[blank_df$metric == "cell type power"] <- sp$off + c(0, 1)
  hline_df$yint[hline_df$metric == "cell type power"] <- split_y(1.0)
  split_breaks <- c(0, 0.25, 0.5, seq(0.75, 1.0, 0.05))
  split_gap <- data.frame(metric = factor("cell type power", levels = metric_levels),
                          ymin = sp$off + sp$h_lo, ymax = sp$off + sp$h_lo + sp$gap)
}

# Direction of "better" per metric, appended to the strip label:
# up arrow = higher is better, down arrow = lower is better.
metric_arrow <- c("PIP" = "\u2191", "CS size" = "\u2193", "CS coverage" = "\u2191",
                  "CS FDR" = "\u2193", "cell type power" = "\u2191",
                  "Runtime per gene (s)" = "\u2193")
arrow_labeller <- as_labeller(function(x)
  paste(vapply(x, function(v) paste(strwrap(v, width = 22), collapse = "\n"), ""),
        metric_arrow[x]))

# SHOW_PREV=0 drops the previous CASE run and writes a separate file
# (sim_<tag>_with_case_updated.png); the default keeps it (..._preview.png).
show_prev <- Sys.getenv("SHOW_PREV", "1") != "0"
if (!show_prev) {
  big <- big %>% filter(method != "case_prev") %>% droplevels()
}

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

split_style <- Sys.getenv("CT_POWER_SPLIT_STYLE", "solid")   # solid | dashed | wave
if (ct_power_split) {
  stopifnot(split_style %in% c("solid", "dashed", "wave"))
  if (split_style == "wave") {
    xx <- seq(0, 1, length.out = 800)
    wv <- 0.2 * sin(2 * pi * 14 * xx)
    wave_grob <- grid::gTree(children = grid::gList(
      grid::polygonGrob(x = c(xx, rev(xx)), y = c(0.2 + wv, rev(0.8 + wv)),
                        gp = grid::gpar(fill = "grey92", col = NA)),
      grid::polylineGrob(x = xx, y = 0.2 + wv, gp = grid::gpar(col = "grey35", lwd = 1.3)),
      grid::polylineGrob(x = xx, y = 0.8 + wv, gp = grid::gpar(col = "grey35", lwd = 1.3))))
    divider <- list(layer(
      data = split_gap["metric"], stat = StatIdentity, position = PositionIdentity,
      geom = ggplot2:::GeomCustomAnn, inherit.aes = FALSE,
      params = list(grob = wave_grob, xmin = -Inf, xmax = Inf,
                    ymin = split_gap$ymin, ymax = split_gap$ymax)))
  } else {
    band <- geom_rect(data = split_gap, inherit.aes = FALSE, fill = "grey92", color = NA,
                      aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax))
    edges <- geom_hline(data = data.frame(metric = split_gap$metric,
                                          y = c(split_gap$ymin, split_gap$ymax)),
                        aes(yintercept = y), color = "grey35", linewidth = 0.35,
                        linetype = if (split_style == "dashed") "22" else "solid")
    divider <- list(band, edges)
  }
  # after geom_blank (layer 2) so the discrete x scale is set up first; below the points
  p$layers <- append(p$layers, divider, after = 2)
  p <- p + scale_y_continuous(
    breaks = function(l) if (l[2] < 0) split_y(split_breaks)
                         else scales::extended_breaks()(l),
    labels = function(b) if (length(b) && all(b < 0, na.rm = TRUE))
        sprintf("%.2f", split_breaks)[match(round(b, 6), round(split_y(split_breaks), 6))]
      else format(b, trim = TRUE, justify = "left"))
}

out_path <- file.path(output_dir, paste0("sim_", sweep_tag,
                             if (show_prev) "_with_case_preview" else "_with_case_updated",
                             if (ct_power_split) paste0("_ctpower_split",
                               if (split_style == "solid") "" else paste0("_", split_style)) else "",
                             ".png"))
ggsave(out_path, p, width = 24, height = 17, units = "cm", dpi = if (show_prev) 300 else 600, bg = "white")
cat("Wrote", out_path, "\n")
