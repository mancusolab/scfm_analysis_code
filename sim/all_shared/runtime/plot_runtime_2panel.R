# Two-panel runtime figure for the all-shared simulation.
#
#   Panel A -- per-gene runtime at the MAIN simulation (canonical baseline,
#              k = 9): one box per method (distribution across the 200 genes)
#              with the per-gene values jittered on top.
#   Panel B -- runtime scaling with the number of cell types k: mean +/- SE
#              across the 200 genes at each k in {5, 7, 9, 11, 13}.
#
# Both panels show per-gene method-CALL runtime (excludes process/library
# startup, so apples-to-apples with CASE's logged compute time), log10 y-axis,
# canonical 5-method palette (4-method canon + CASE orange). Data is the
# per-gene timing benchmark under sweep_k/timing/results -- no re-run.
#
# Shared bottom legend (cowplot::get_legend -- panel A has no legend, panel B
# carries the line/colour mapping; mixed geoms defeat patchwork guide
# collection). Bold A/B
# part-letters flush top-left per project canon.

suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(cowplot)
})

style_dir <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style"
source(file.path(style_dir, "method_palette.R"))   # method_levels/colors/labels
source(file.path(style_dir, "fig_theme.R"))        # fig_theme() house style

# 5-method order / palette (case_levels, case_colors, case_labels) come from
# method_palette.R: chronological SuSiE, CAFEH, mvSuSiE, CASE, scFM.
# Never hard-code the order here.

res_dir <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/all_shared/sweep_k/timing/results"
out_png <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/sim_all_shared/sim_runtime_2panel.png"

read_many <- function(pattern) {
  files <- Sys.glob(file.path(res_dir, pattern))
  if (length(files) == 0) return(NULL)
  do.call(rbind, lapply(files, function(f)
    tryCatch(read.table(f, sep = "\t", header = TRUE,
                        stringsAsFactors = FALSE), error = function(e) NULL)))
}

baseline <- read_many("*.timing_baseline.tsv")   # scfm / susie / cafeh
mvsusie  <- read_many("*.timing_mvsusie.tsv")     # mv_susie
# CASE timing = locked null-variant noise-correlation run (2026-11-14; was
# case_timing.tsv), same run as Figures 2 / 3 and the supplementary tables.
case     <- tryCatch(read.table(file.path(res_dir, "case_nullV_timing.tsv"),
                     sep = "\t", header = TRUE, stringsAsFactors = FALSE),
                     error = function(e) NULL)

keep <- c("gene", "k", "method", "time_sec")
dat <- rbind(
  if (!is.null(baseline)) baseline[, keep] else NULL,
  if (!is.null(mvsusie))  mvsusie[, keep]  else NULL,
  if (!is.null(case))     case[, keep]     else NULL
)
dat <- dat[is.finite(dat$time_sec), ]
dat$method <- factor(dat$method, levels = case_levels)

# shared y breaks/labels AND a shared y-range across both panels (log10), so a
# decade is the same physical height in A and B and a given runtime sits at the
# same height in both panels (no cross-panel scale distortion).
y_breaks <- c(0.1, 0.3, 1, 3, 10, 30, 100, 300, 1000, 3000)
y_labels <- c("0.1", "0.3", "1", "3", "10", "30", "100", "300", "1000", "3000")
y_limits <- c(0.03, 2500)   # covers the full per-gene range in panel A

# House style: fig_theme() = theme_classic(13) + black panel border +
# aspect.ratio = 1 (no background gridlines). Add top headroom so the A/B
# part-letters clear the top y-tick.
# Rendered at the Cell Press full-page width (17.4 cm) so base_size 10 is the
# printed size (MASTER section 9.2.2; 2026-10-19). Previously 30 x 16 cm at
# base_size 13, which printed at ~6 pt ticks / ~5.4 pt median labels.
base_theme <- fig_theme(base_size = 10) +
  theme(plot.margin = margin(10, 5, 3, 3))

# ----------------------------------------------------------------------------
# Panel A -- per-gene runtime at the main sim (k = 9)
# ----------------------------------------------------------------------------
datA <- dat[dat$k == 9, ]

# Median runtime per method, formatted, placed in the gap to the right of each
# box so the ~10^3x spread that the log axis compresses is readable as absolute
# numbers (CASE vs CAFEH). Data-value annotation per §9.2.1.
fmt_sec <- function(t) ifelse(t >= 10,  sprintf("%.0f s", t),
                       ifelse(t >= 1,   sprintf("%.1f s", t),
                                        sprintf("%.2f s", t)))
medA <- datA %>% group_by(method) %>%
  summarise(med = median(time_sec), .groups = "drop")
medA$lab <- fmt_sec(medA$med)

pA <- ggplot(datA, aes(x = method, y = time_sec, fill = method)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.55,
               colour = "grey25", linewidth = 0.4) +
  geom_jitter(aes(colour = method), width = 0.16, height = 0,
              size = 0.8, alpha = 0.5, show.legend = FALSE) +
  geom_text(data = medA, aes(x = method, y = med, label = lab),
            inherit.aes = FALSE, nudge_x = 0.34, hjust = 0,
            size = 2.5, fontface = "bold", colour = "grey15") +   # 2.5 mm = 7 pt
  scale_fill_manual(values = case_colors) +
  scale_colour_manual(values = case_colors) +
  scale_x_discrete(labels = case_labels,
                   expand = expansion(add = c(0.6, 0.95))) +
  scale_y_log10(breaks = y_breaks, labels = y_labels, limits = y_limits) +
  annotation_logticks(sides = "l", colour = "grey55", linewidth = 0.25) +
  labs(x = NULL, y = "Runtime per gene (s)") +
  base_theme +
  theme(legend.position = "none",
        axis.text.x = element_text(size = 8))

# ----------------------------------------------------------------------------
# Panel B -- runtime vs number of cell types k (mean +/- SE)
# ----------------------------------------------------------------------------
summ <- dat %>%
  group_by(method, k) %>%
  summarise(n = n(), mean_t = mean(time_sec),
            se = sd(time_sec) / sqrt(n()), .groups = "drop") %>%
  mutate(lo = pmax(mean_t - se, 1e-3), hi = mean_t + se)

pB <- ggplot(summ, aes(x = k, y = mean_t, color = method, group = method)) +
  geom_line(linewidth = 0.7) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.25, linewidth = 0.4) +
  geom_point(size = 1.6) +
  scale_color_manual(values = case_colors, labels = case_labels,
                     breaks = case_levels, name = "Method") +
  scale_x_continuous(breaks = sort(unique(summ$k))) +
  scale_y_log10(breaks = y_breaks, labels = y_labels, limits = y_limits) +
  annotation_logticks(sides = "l", colour = "grey55", linewidth = 0.25) +
  labs(x = "Number of cell types", y = "Runtime per gene (s)") +
  base_theme +
  theme(legend.position = "bottom", legend.direction = "horizontal")

# ----------------------------------------------------------------------------
# Shared bottom legend + A/B part-letters
# ----------------------------------------------------------------------------
shared_legend <- get_legend(
  pB + guides(color = guide_legend(nrow = 1, override.aes = list(size = 2.2))) +
       theme(legend.position = "bottom",
             legend.title = element_text(size = 9),
             legend.text  = element_text(size = 9)))

row <- plot_grid(
  pA,
  pB + theme(legend.position = "none"),
  labels = c("A", "B"), label_size = 12, label_fontface = "bold",
  label_x = 0.01, label_y = 0.995, hjust = 0, vjust = 1,
  ncol = 2, align = "h", axis = "tb")

fig <- plot_grid(row, shared_legend, ncol = 1, rel_heights = c(1, 0.10))

ggsave(out_png, fig, width = 17.4, height = 9.3, units = "cm", dpi = 600, bg = "white")

cat("panel A (k = 9) median runtime (s):\n")
print(as.data.frame(datA %>% group_by(method) %>%
        summarise(median_t = median(time_sec), .groups = "drop")), digits = 3)
cat("\nwrote", out_png, "\n")
