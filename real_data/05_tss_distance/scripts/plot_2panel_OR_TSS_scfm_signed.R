# DECIDED manuscript TSS 2-panel (§7.4.1): Panel A = 3-method forest OR
# (identical to plot_2panel_OR_TSS.R), Panel B = scFM-only SIGNED
# distance-to-TSS line plot (50 bins from -500kb to +500kb, 20kb each),
# showing upstream-vs-downstream distribution around the TSS.
# CAFEH dropped from real data 2026-07-16 (sim FDR too high; see MASTER §1).
# Canonical palette, shared bottom legend on Panel A only, no in-figure
# titles. Panel B uses scFM-red line + a TSS reference line at x = 0.

library(ggplot2)
library(dplyr)
library(cowplot)

STYLE_DIR <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style"
source(file.path(STYLE_DIR, "method_palette.R"))

# --- drop CAFEH locally (shared palette is left intact for the sim figures) ---
keep_methods  <- c("scfm", "mv_susie", "susie")
method_levels <- method_levels[method_levels %in% keep_methods]
method_colors <- method_colors[keep_methods]
method_labels <- method_labels[keep_methods]

META_F <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/03_enrichment/output/meta_enrichment_by_method_anno.tsv"
TSS_F  <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/05_tss_distance/output/tss_distance_bins50_summary_scfm_signed.csv"

OUT <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/real_data/enrichment/2panel_OR_TSS_scfm_signed.png"
dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)

normalize_method <- function(x) ifelse(x == "mvsusie", "mv_susie", x)

# ---- Panel A: 3-method forest OR (identical to plot_2panel_OR_TSS.R) ----
or_df <- read.delim(META_F, stringsAsFactors = FALSE)
or_df$method <- normalize_method(or_df$method)
or_df <- or_df[or_df$method %in% method_levels, ]      # drop CAFEH rows
or_df$method <- factor(or_df$method, levels = method_levels)
anno_order <- or_df %>%
  group_by(anno) %>%
  summarise(mean_or = mean(meta_or, na.rm = TRUE)) %>%
  arrange(mean_or) %>% pull(anno)
or_df$anno <- factor(or_df$anno, levels = anno_order)

panel_a <- ggplot(or_df, aes(x = meta_or, y = anno, color = method)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper),
                 height = 0.3, linewidth = 0.7,
                 position = position_dodge(width = 0.7)) +
  geom_point(size = 3, position = position_dodge(width = 0.7)) +
  scale_color_manual(values = method_colors, labels = method_labels,
                     name = "Method") +
  scale_x_log10() +
  labs(x = "Odds ratio (95% CI, log scale)", y = NULL) +
  theme_classic(base_size = 13) +
  theme(plot.margin = margin(t = 18, r = 10, b = 6, l = 18))

# ---- Panel B (alt v2): scFM signed-distance line plot ----
line_df <- read.csv(TSS_F, stringsAsFactors = FALSE)

panel_b <- ggplot(line_df, aes(x = bin_mid_kb, y = fraction)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50",
             linewidth = 0.5) +
  geom_line(color = method_colors["scfm"], linewidth = 1.0) +
  geom_point(color = method_colors["scfm"], size = 0.9) +
  scale_x_continuous(
    limits = c(-500, 500),
    breaks = seq(-500, 500, by = 100),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08)),
                     labels = scales::percent_format(accuracy = 1)) +
  labs(x = "distance to TSS (kb)",
       y = "Frequency of eQTLs") +
  theme_classic(base_size = 13) +
  theme(plot.margin = margin(t = 18, r = 18, b = 6, l = 6))

# ---- Layout: shared bottom legend (Panel A's 3-method legend) ----
legend <- get_legend(
  panel_a + theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box.margin = margin(0, 0, 0, 0)
  )
)
strip_legend <- function(p) p + theme(legend.position = "none")

panels <- plot_grid(strip_legend(panel_a), strip_legend(panel_b),
                    ncol = 2, rel_widths = c(1.05, 1),
                    align = "h", axis = "tb",
                    labels = c("A", "B"),
                    label_size = 18, label_fontface = "bold",
                    label_x = 0.025, label_y = 1,
                    hjust = 0, vjust = 1.5)

combined <- plot_grid(panels, legend, ncol = 1, rel_heights = c(1, 0.08))
combined <- ggdraw() + draw_plot(combined) +
  theme(plot.background = element_rect(fill = "white", color = NA))

ggsave(OUT, combined, width = 14, height = 7, dpi = 300)
cat("Wrote", OUT, "\n")

# Quick console summary
cat("\nPanel B scFM signed 50-bin summary (top 10 bins by count):\n")
print(head(line_df %>% arrange(desc(n)), 10))
cat(sprintf("\nTotal scFM SNPs in [-500kb, +500kb): %d\n", sum(line_df$n)))
cat(sprintf("Sum upstream (mid<0): %d  (%.1f%%)\n",
            sum(line_df$n[line_df$bin_mid_kb < 0]),
            100 * sum(line_df$n[line_df$bin_mid_kb < 0]) / sum(line_df$n)))
cat(sprintf("Sum downstream (mid>0): %d  (%.1f%%)\n",
            sum(line_df$n[line_df$bin_mid_kb > 0]),
            100 * sum(line_df$n[line_df$bin_mid_kb > 0]) / sum(line_df$n)))
