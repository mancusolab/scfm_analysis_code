# PREVIEW (not for promotion) -- CASE rerun, docs/sim_case_rerun.md.
# Fork of compare_methods_sweep_c_final_with_case.R with three scoring changes:
#   CASE   V from null SNPs (paper's estimator); PIP = maximum over cell types;
#          credible-set metrics recomputed from the new posterior.
#   SuSiE  PIP = maximum over cell types (credible sets unchanged).
#   CAFEH  PIP = CAFEH's own per-variant PIP, get_pip() (credible sets unchanged).
# The previous CASE run (V = cor(Z), joint PIP) is drawn in grey as
# "CASE, previous" for comparison. The cell-type strips still come
# from the previous CASE run, so CASE appears there only as "CASE, previous".
# Writes sim_sweep_c_final_with_case_preview.png; promoted figures are untouched.
#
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
source(file.path(STYLE_DIR, "panel_helpers_with_case.R"))  # case_* + .case_*_cols
# order from method_palette.R (chronological, 2026-10-09); "CASE, previous"
# sits right after CASE.
case_levels <- append(case_levels, "case_prev", after = match("case", case_levels))
case_colors <- c(case_colors, case_prev = "#9A9A9A")
case_labels <- c(case_labels, case_prev = "CASE, previous")
fig_scale_color_case <- function() scale_color_manual(values = case_colors,
                                                      labels = case_labels)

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
# Previous-scoring CASE aggregates, archived 2026-09-28 before the production
# runners were switched (the live *_case_* files now hold the locked scoring).
cagg <- function(m) file.path(output_dir, "_previous_scoring_2026-09-28",
          paste0(sweep_tag, "_allgenes_sim_results_case_", m, ".tsv"))
nagg <- function(m) file.path(output_dir,
          paste0(sweep_tag, "_allgenes_sim_results_case_nullV_", m, ".tsv"))
pip_defs <- read.delim(file.path(output_dir,
          paste0(sweep_tag, "_allgenes_sim_results_pip_defs.tsv")),
          header = TRUE, stringsAsFactors = FALSE)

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
    select(c, scfm, mv_susie) %>%
    pivot_longer(c(scfm, mv_susie), names_to = "method", values_to = "value"),
  pip_defs %>% transmute(c, method = "susie", value = susie_max),
  pip_defs %>% transmute(c, method = "cafeh", value = cafeh_native),
  rd(nagg("pip"), c(.case_pip_cols, "value_joint")) %>%
    transmute(c, method = "case", value),
  rd(cagg("pip"), .case_pip_cols) %>% transmute(c, method = "case_prev", value)
)
# Credible-set size. scFM / mvSuSiE / CAFEH report one set per signal and keep
# their values. SuSiE and CASE report sets per cell type, scored as the union
# per signal (score_cs_size_per_signal.py), replacing union / n_cell_types.
cs_signal <- read.delim(file.path(output_dir,
          paste0(sweep_tag, "_allgenes_sim_results_cs_size_signal.tsv")),
          header = TRUE, stringsAsFactors = FALSE)
joint3 <- c("scfm", "mv_susie", "cafeh")
cs <- bind_rows(
  rd(agg("cs_size"), .cs_size_cols) %>%
    select(c, all_of(joint3)) %>%
    pivot_longer(all_of(joint3), names_to = "method", values_to = "value") %>%
    filter(value > 0),
  cs_signal %>% transmute(c, method, value = size_union)
)
cov <- bind_rows(
  rd(agg("acc"), .acc_cols) %>% transmute(c, method = Method, value = accuracy),
  rd(nagg("acc"), .case_acc_cols) %>% transmute(c, method = "case", value = accuracy),
  rd(cagg("acc"), .case_acc_cols) %>% transmute(c, method = "case_prev", value = accuracy)
)
# Credible-set FDR. scFM / mvSuSiE / CAFEH report one set per signal: false
# sets / sets, unchanged. SuSiE and CASE report sets per cell type; since
# 2026-09-30 they are scored per SIGNAL, the unit their credible-set size
# already uses: a signal is false when none of its sets holds a causal variant,
# value = false signals / signals, 0 when nothing is reported. Before, the
# count was per cell-type set pooled over cell types, which counts one shared
# true effect once per cell type (docs/sim_case_rerun.md, 2026-09-30).
stopifnot("has_causal" %in% names(cs_signal))
fdp_joint <- rd(agg("fdp"), .fdp_cols)
runs <- fdp_joint %>% distinct(Gene, seed, c)
fdp_signal <- tidyr::crossing(runs, method = unique(cs_signal$method)) %>%
  left_join(cs_signal %>% group_by(Gene, seed, method) %>%
              summarise(value = mean(has_causal == 0), .groups = "drop"),
            by = c("Gene", "seed", "method")) %>%
  mutate(value = ifelse(is.na(value), 0, value))
fdp <- bind_rows(
  fdp_joint %>% filter(Method != "susie") %>% transmute(c, method = Method, value = fdp),
  fdp_signal %>% transmute(c, method, value)
)

# --- cell-type-identifier metrics (pre-aggregated; drop c = 1) --------------
ct <- read.table(file.path(ct_dir, "celltype_fdr_by_c.tsv"),
                 sep = "\t", header = TRUE)
# INCLUDE_C1=1 (exploratory look, user 2026-11-04) keeps the c = 1 point of the
# two cell-type strips and writes a separate *_c1_exploratory.png. The four
# fine-mapping strips have no c = 1 run (sweep_c_final is c in {3, 5, 7}), so
# their x = 1 position stays empty. Default (unset): c = 1 dropped, as on Figure 3.
include_c1 <- Sys.getenv("INCLUDE_C1", "0") == "1"
if (!include_c1) ct <- ct[ct$c != 1, ]
ct$method[ct$method == "case"] <- "case_prev"
ct_new_path <- file.path(ct_dir, "celltype_fdr_by_c_case_nullV.tsv")
if (file.exists(ct_new_path)) {
  ct_new <- read.table(ct_new_path, sep = "\t", header = TRUE)
  ct <- bind_rows(ct, if (include_c1) ct_new else ct_new[ct_new$c != 1, ])
}
ct_fdr <- ct %>% transmute(c, method, mean = mean_fdr,
                           lower = fdr_ci_lo, upper = fdr_ci_hi,
                           metric = "cell type FDR")
ct_pow <- ct %>% transmute(c, method, mean = mean_power,
                           lower = power_ci_lo, upper = power_ci_hi,
                           metric = "cell type power")

# --- one long summary table, faceted by metric -----------------------------
fm_summary <- bind_rows(summ(pip, "PIP"), summ(cs, "CS size"),
                        summ(cov, "CS coverage"),
                        summ(fdp, "CS FDR"))
write.table(fm_summary, file.path(output_dir, paste0(sweep_tag, "_preview_summary.tsv")),
            sep = "\t", row.names = FALSE, quote = FALSE)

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
  # anchor on the FIRST level: this layer trains the discrete x scale before the
  # points do, so anchoring on "3" would put 3 ahead of 1 when INCLUDE_C1=1
  c = factor(levels(big$c)[1], levels = levels(big$c)),
  y = rep(c(0, 1), times = length(prop_metrics)))
# CT_POWER_YMIN=<value> (exploratory look, user 2026-11-04) starts the cell type
# power strip at that value instead of 0 and writes a separate file. Default 0:
# all proportion strips span 0-1, as on the staged / promoted Figure 3.
ct_power_ymin <- as.numeric(Sys.getenv("CT_POWER_YMIN", "0"))
blank_df$y[blank_df$metric == "cell type power" & blank_df$y == 0] <- ct_power_ymin
# CT_POWER_YMIN >= 0.8 is the ZOOM variant: a method whose cell type power sits
# below the window (per-cell-type SuSiE, about 0.43) is blanked in that strip only.
# NA rather than dropped, so the dodge slots of the other methods stay where
# they are in every strip. The caption must state the blanked method's value.
if (ct_power_ymin >= 0.8) {
  off <- big$metric == "cell type power" & !is.na(big$mean) & big$mean < ct_power_ymin
  cat("zoom variant: blanked in the cell type power strip:",
      paste(unique(as.character(big$method[off])), collapse = ", "), "\n")
  big[off, c("mean", "lower", "upper")] <- NA
}
# CT_POWER_INSET=1 is the INSET variant: the strip keeps its 0-1 axis and gets a
# small zoomed inset (0.90-1.00) of the methods near 1, drawn in the empty band
# between SuSiE and the top cluster.
ct_power_inset <- Sys.getenv("CT_POWER_INSET", "0") == "1"
hline_df <- data.frame(
  metric = factor(c("CS FDR", "cell type FDR",
                    "cell type power"), levels = metric_levels),
  yint = c(0.10, 0.10, 1.0))

# CT_POWER_SPLIT=1 is the SPLIT (broken-axis) variant: the cell type power strip
# shows 0-0.5 below and 0.9-1.0 above, separated by a grey divider band. Done by
# mapping that strip's values piecewise-linearly onto display coordinates
# 100-101 (an offset no other strip uses, so the break / label functions can
# recognise the strip); nothing between 0.5 and 0.9 may exist (checked).
ct_power_split <- Sys.getenv("CT_POWER_SPLIT", "0") == "1"
if (ct_power_split) {
  sp <- list(lo = c(0, 0.5), hi = c(0.9, 1.0), off = 100, h_lo = 0.36, gap = 0.10)  # gap wide enough that the 0.50 / 0.90 tick labels clear each other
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
  split_breaks <- c(0, 0.25, 0.5, 0.9, 0.95, 1.0)
  split_gap <- data.frame(metric = factor("cell type power", levels = metric_levels),
                          ymin = sp$off + sp$h_lo, ymax = sp$off + sp$h_lo + sp$gap)
}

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

# SHOW_PREV=0 drops the previous CASE run and writes a separate file
# (sim_<tag>_with_case_updated.png); the default keeps it (..._preview.png).
show_prev <- Sys.getenv("SHOW_PREV", "1") != "0"
if (!show_prev) {
  big <- big %>% filter(method != "case_prev") %>% droplevels()
}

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

if (ct_power_split) {
  # Divider style: CT_POWER_SPLIT_STYLE = solid (default) | dashed | wave.
  split_style <- Sys.getenv("CT_POWER_SPLIT_STYLE", "solid")
  stopifnot(split_style %in% c("solid", "dashed", "wave"))
  if (split_style == "wave") {
    # two sine curves with the band between them, drawn as one grob confined to
    # this facet (an annotation, so it does not train the x scale)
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
    breaks = function(l) if (l[1] >= sp$off - 1) split_y(split_breaks)
                         else scales::extended_breaks()(l),
    labels = function(b) if (length(b) && all(b >= sp$off - 1, na.rm = TRUE))
        sprintf("%.2f", split_breaks)[match(round(b, 6), round(split_y(split_breaks), 6))]
      else format(b, trim = TRUE, justify = "left"))
}

if (ct_power_ymin > 0) {
  # keep the 0.25-step ticks of the other proportion strips on the shortened
  # strip (ggplot's default there is 0.4 / 0.6 / 0.8 / 1.0); every other strip
  # keeps its default breaks
  short_breaks <- if (ct_power_ymin >= 0.8) seq(ct_power_ymin, 1, 0.05) else seq(0.25, 1, 0.25)
  p <- p + scale_y_continuous(breaks = function(l)
    if (l[1] > 0.1 && l[2] <= 1.1) short_breaks else scales::extended_breaks()(l))
}

if (ct_power_inset) {
  inset_lo <- 0.90
  inset_df <- big %>% filter(metric == "cell type power") %>%
    mutate(off   = mean < inset_lo,
           mean  = ifelse(off, NA, mean),
           lower = ifelse(off, NA, lower),
           upper = ifelse(off, NA, upper))
  inset_plot <- ggplot(inset_df, aes(x = c, y = mean, color = method, group = method)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "grey50", linewidth = 0.3) +
    geom_point(size = 2.4, shape = 18, position = dodge, na.rm = TRUE) +
    geom_errorbar(aes(ymin = lower, ymax = upper), linewidth = 0.5, width = 0.3,
                  position = dodge, na.rm = TRUE) +
    fig_scale_color_case() +
    scale_y_continuous(limits = c(inset_lo, 1.005), breaks = c(0.90, 0.95, 1.00),
                       labels = c("0.90", "0.95", "1.00"),
                       expand = expansion(mult = c(0.03, 0.08))) +
    labs(x = NULL, y = NULL) +
    fig_theme(base_size = 9) +
    theme(aspect.ratio = NULL, legend.position = "none",
          panel.border = element_rect(color = "grey35", fill = NA, linewidth = 0.4),
          axis.line = element_blank(),
          axis.text = element_text(size = 8.5, color = "grey20"),
          axis.ticks = element_line(linewidth = 0.3),
          plot.background = element_rect(fill = "white", color = NA),
          plot.margin = margin(2, 5, 1, 2))
  # annotation_custom restricted to ONE facet: a layer whose data carries the
  # facet variable is drawn only in that panel.
  annotation_custom_facet <- function(grob, xmin, xmax, ymin, ymax, data) {
    layer(data = data, stat = StatIdentity, position = PositionIdentity,
          geom = ggplot2:::GeomCustomAnn, inherit.aes = FALSE,
          params = list(grob = grob, xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax))
  }
  p <- p + annotation_custom_facet(
    ggplotGrob(inset_plot), xmin = 0.5, xmax = 3.5, ymin = 0.53, ymax = 0.90,
    data = data.frame(metric = factor("cell type power", levels = metric_levels)))
}

out_path <- file.path(output_dir, paste0("sim_", sweep_tag,
                             if (show_prev) "_with_case_preview" else "_with_case_updated",
                             if (include_c1) "_c1_exploratory" else "",
                             if (ct_power_ymin > 0) paste0("_ctpower_from_", ct_power_ymin) else "",
                             if (ct_power_inset) "_ctpower_inset" else "",
                             if (ct_power_split) paste0("_ctpower_split",
                               if (split_style == "solid") "" else paste0("_", split_style)) else "",
                             ".png"))
ggsave(out_path, p, width = 24, height = 17, units = "cm", dpi = if (show_prev) 300 else 600,
       bg = "white")
cat("Wrote", out_path, "\n")
