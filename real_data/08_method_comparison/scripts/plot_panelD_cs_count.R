# Panel D — credible-sets-per-eGene distribution (scFM vs mvSuSiE vs CASE;
# CASE added 2026-09-29. CASE has no effect-count cap, so genes with > 10
# sets are outside the 1..10 bins -- the aggregator logs how many).
# Independent figure (sibling of A/B/C in methods_3panel_comparison.png,
# not a 4th panel). Within-method denominator: scFM 3,139 eGenes, mvSuSiE
# 3,248 eGenes. Canonical palette, theme_classic, no in-figure title.
# y-axis is log10 (counts span 1..2618) so the heavy tail (n_cs >= 4) is
# legible in a single panel — replaces the earlier linear axis + inset zoom.

library(ggplot2)
library(dplyr)
library(cowplot)

STYLE_DIR <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style"
source(file.path(STYLE_DIR, "method_palette.R"))

IN_CSV <- Sys.getenv("IN_CSV", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/08_method_comparison/output/cs_count_per_egene_summary.csv")
OUT    <- Sys.getenv("OUT",    "/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/real_data/methods_panelD_cs_count_per_egene.png")
# CASE (added to real data 2026-09-29): colour shared with the sim figures
# (sim/_style/panel_helpers_with_case.R); the shared palette file is left intact.
method_levels <- c(method_levels, "case")
method_colors["case"] <- "#E69F00"
method_labels["case"] <- "CASE"
dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)

normalize_method <- function(x) ifelse(x == "mvsusie", "mv_susie", x)
df <- read.csv(IN_CSV, stringsAsFactors = FALSE)
# METHODS (env, comma-separated) picks the series; the supplementary figure
# uses "scfm,mv_susie".
panel_methods <- strsplit(Sys.getenv("METHODS", "scfm,mv_susie,case"), ",")[[1]]
stopifnot(all(panel_methods %in% names(method_colors)))
# Display order is chronological (case_levels in method_palette.R).
panel_methods <- case_levels[case_levels %in% panel_methods]
df$method <- factor(normalize_method(df$method), levels = panel_methods)
df <- df[!is.na(df$method), ]

# Restrict palette to the methods in this comparison
two_colors <- method_colors[panel_methods]
two_labels <- method_labels[panel_methods]

# On a log10 axis a count of 1 sits on the floor (log10(1) = 0) and its bar has
# no visible height; the value labels above every non-zero bar keep those
# single-gene bins (scFM n_cs=6, mvSuSiE n_cs=7) readable.
y_breaks <- c(1, 10, 100, 1000)

make_panel <- function(data, with_legend = TRUE,
                       label_size = 2.4, base_size = 14) {   # 2.4: three bars per bin since CASE (2026-09-29); 3.2 collided at n_cs = 1
  ggplot(data, aes(x = factor(n_cs, levels = 1:10),
                   y = n_genes, fill = method)) +
    geom_col(position = position_dodge(width = 0.78), width = 0.72,
             color = "black", linewidth = 0.15) +
    geom_text(aes(label = ifelse(n_genes > 0, n_genes, "")),
              position = position_dodge(width = 0.78),
              vjust = -0.4, size = label_size) +
    scale_fill_manual(values = two_colors, labels = two_labels,
                      name = "Method") +
    scale_y_log10(breaks = y_breaks,
                  labels = function(x) format(x, big.mark = ",",
                                              scientific = FALSE, trim = TRUE),
                  expand = expansion(mult = c(0, 0.08))) +
    labs(x = "Number of credible sets per eGene",
         y = "Number of eGenes") +
    theme_classic(base_size = base_size) +
    theme(
      legend.position = if (with_legend) "bottom" else "none",
      legend.direction = "horizontal",
      legend.box.margin = margin(0, 0, 0, 0),
      plot.margin = margin(t = 10, r = 10, b = 6, l = 10)
    )
}

# Count labels: 3.2 mm with two bars per bin; 2.4 mm once CASE adds a third
# (3.2 collided at n_cs = 1). At 17.4 cm print width 3.2 mm is ~6.2 pt.
n_methods <- length(unique(df$method))
main_p <- make_panel(df, with_legend = TRUE,
                     label_size = if (n_methods <= 2) 3.2 else 2.4)

# No panel letter (removed 2026-11-04): the figure is a standalone
# supplementary figure and is numbered in the manuscript, not in the PNG.
p <- main_p

ggsave(OUT, p, width = 10, height = 5.5, dpi = 300, bg = "white")
cat("Wrote", OUT, "\n\n")

# Console sanity dump
cat("Per-method CS-count distribution:\n")
print(df %>% arrange(method, n_cs))
cat(sprintf("\nTotals (genes within 1..10 sets): scFM = %d, mvSuSiE = %d, CASE = %d\n",
            sum(df$n_genes[df$method == "scfm"]),
            sum(df$n_genes[df$method == "mv_susie"]),
            sum(df$n_genes[df$method == "case"])))
