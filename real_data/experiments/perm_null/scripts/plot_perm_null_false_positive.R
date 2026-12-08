# False-positive rate under the genotype-shuffled permutation null on OneK1K
# (docs/real_data_perm_null.md). Standalone panel,
# companion to simulation Figures 2 / 3, which are not touched.
#
# Input : results/real_data_perm_null/perm_null_false_positive_summary.tsv
# Output: output/real_data_perm_null/perm_null_false_positive_<arm>.png, one per
#         expression arm (stored / recomputed), same y limits in both.
# Left  : share of genes with >= 1 credible set (Wilson 95% interval).
# Right : mean number of credible sets per gene (normal 95% interval).
# Every set is false by construction, so no false-discovery label appears.
# Style : theme_classic, canonical method palette (+ CASE #E69F00, as in
#         plot_cs_per_celltype_4methods.R), no title / subtitle / caption.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(cowplot)
})

V2_ROOT <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
IN_TSV  <- file.path(V2_ROOT, "results", "real_data_perm_null", "perm_null_false_positive_summary.tsv")
OUT_DIR <- file.path(V2_ROOT, "output", "real_data_perm_null")

source(file.path(V2_ROOT, "sim", "_style", "method_palette.R"))  # case_levels / case_colors / case_labels
# METHODS (env, comma-separated) picks the series; "…,cafeh" adds CAFEH as an
# exploratory fifth series (2026-10-07) and appends _with_cafeh to the file names.
# Display order is NOT the env order: it is the chronological house order from
# method_palette.R (SuSiE, CAFEH, mvSuSiE, CASE, scFM),
# restricted to the methods picked.
picked <- strsplit(Sys.getenv("METHODS", "scfm,mv_susie,susie,case"), ",")[[1]]
stopifnot(all(picked %in% case_levels))
panel_methods <- case_levels[case_levels %in% picked]
SUFFIX <- if ("cafeh" %in% panel_methods) "_with_cafeh" else ""

df <- read.delim(IN_TSV, stringsAsFactors = FALSE) %>%
  filter(method %in% panel_methods) %>%
  mutate(method = factor(method, levels = panel_methods))
share_max <- max(df$share_hi) * 1.08
mean_max  <- max(df$mean_hi) * 1.08

bar <- function(d, y, lo, hi, ylab, ymax) {
  ggplot(d, aes(x = method, y = .data[[y]], fill = method)) +
    geom_col(width = 0.7, color = "black", linewidth = 0.2) +
    geom_errorbar(aes(ymin = .data[[lo]], ymax = .data[[hi]]), width = 0.2, linewidth = 0.3) +
    scale_fill_manual(values = case_colors[panel_methods], guide = "none") +
    scale_x_discrete(labels = case_labels[panel_methods]) +
    scale_y_continuous(limits = c(0, ymax), expand = expansion(mult = c(0, 0))) +
    labs(x = NULL, y = ylab) +
    theme_classic(base_size = if (length(panel_methods) > 4) 8 else 9) +
    theme(axis.text.x = element_text(color = "black"),
          plot.margin = margin(t = 8, r = 6, b = 4, l = 6))
}

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
for (a in unique(df$arm)) {
  d <- filter(df, arm == a)
  p <- plot_grid(
    bar(d, "share_genes_with_set", "share_lo", "share_hi",
        "Proportion of genes with a false credible set", share_max),
    bar(d, "mean_sets_per_gene", "mean_lo", "mean_hi",
        "Mean number of false credible sets per gene", mean_max),
    nrow = 1, align = "h")
  out <- file.path(OUT_DIR, paste0("perm_null_false_positive_", a, SUFFIX, ".png"))
  ggsave(out, p, width = 16, height = 8, units = "cm", dpi = 600, bg = "white")
  cat("Wrote", out, "\n")
}
print(df %>% select(arm, method, n_genes, n_genes_with_set, share_genes_with_set, mean_sets_per_gene))
