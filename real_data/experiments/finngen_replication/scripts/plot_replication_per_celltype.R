#!/usr/bin/env Rscript
# Bar plot of the credible set replication rate in FinnGen, one bar per OneK1K
# cell type, over the credible sets the method calls active in that cell type.
# Bars carry the OneK1K cell type colours. Error bars: 95% Wilson interval.
# Dashed line: rate expected by chance (p < 0.05 and matching direction = 0.025).
# Usage : Rscript plot_replication_per_celltype.R <susie|mvsusie|scfm>
# Input : output/replication/<method>_replication_by_celltype.tsv
# Output: output/replication/<method>_replication_per_celltype.png

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

tag <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(tag %in% c("susie", "mvsusie", "scfm"))

V2_ROOT <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
ROOT    <- file.path(V2_ROOT, "real_data", "experiments", "finngen_replication", "output", "replication")
IN_TSV  <- file.path(ROOT, paste0(tag, "_replication_by_celltype.tsv"))
OUT_PNG <- file.path(ROOT, paste0(tag, "_replication_per_celltype.png"))

# OneK1K cell type palette (real_data/04_entropy/scripts/plot_upset_celltype.R).
ct_colors <- c(
  T4     = "#8B4789",
  T8     = "#4682B4",
  NK     = "#228B22",
  BMem   = "#FFD700",
  BIN    = "#FFA500",
  MonoC  = "#FF8C00",
  MonoNC = "#CD853F",
  DC     = "#DC143C"
)
# Cell type codes as used across the codebase (T4, T8, NK, ...).
CT_ORDER_X <- c("T4", "T8", "NK", "BIN", "BMem", "MonoC", "MonoNC", "DC")

df <- read.delim(IN_TSV, stringsAsFactors = FALSE) %>%
  filter(group == "active") %>%
  mutate(ct   = factor(cell_type, levels = CT_ORDER_X),
         name = factor(cell_type, levels = CT_ORDER_X))
stopifnot(!any(is.na(df$name)), nrow(df) == length(CT_ORDER_X))

p <- ggplot(df, aes(x = name, y = replication_rate, fill = ct)) +
  geom_col(width = 0.7, color = "black", linewidth = 0.2) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.25, linewidth = 0.3) +
  geom_hline(yintercept = 0.025, linetype = "dashed", linewidth = 0.3) +
  scale_fill_manual(values = ct_colors, guide = "none") +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Cell type", y = "Fraction of credible sets\nreplicated in FinnGen") +
  theme_classic(base_size = 11) +
  theme(plot.margin = margin(t = 8, r = 6, b = 4, l = 8))

ggsave(OUT_PNG, p, width = 16, height = 10.5, units = "cm", dpi = 600, bg = "white")
cat("Wrote", OUT_PNG, "\n")
