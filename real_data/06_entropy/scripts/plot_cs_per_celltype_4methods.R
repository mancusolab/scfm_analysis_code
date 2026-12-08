# Number of fine-mapped effects per cell type — scFM / mvSuSiE / SuSiE / CASE.
# Standalone panel (2026-09-30, user decision): successor of the scFM-vs-SuSiE
# inset removed from the Figure 6C upset on 2026-09-23. The upset is untouched;
# placement / panel letter of this panel is pending.
#
# Universe: set by the aggregator — the 4-way consensus eGenes (2,479, no tag)
# or the union of the four methods'
# eGene lists (4,725, `--tag=union`); NOT the scFM eGene universe of Figure
# 6A–C. Counting rules per method: see aggregate_cs_by_celltype_4methods.py
# (one count = one effect x active CT).
#
# Input : output/cs_count_by_celltype_4methods[_<tag>].tsv
# Output: output/cs_per_celltype_4methods[_<tag>].png (copy in output/real_data/)
# Style : theme_classic, canonical method palette (+ CASE #E69F00), full
#         English cell-type names, no title/subtitle/caption. Per-bar count
#         labels only with `--labels` (36 bars on a 16 cm panel).
# x order = upset matrix row order (descending scFM count over the 3,139
# universe: T4, T8, NK, BIN, BMem, MonoC, MonoNC, DC, Plasma), fixed so the
# panel reads alongside Figure 6C.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

args       <- commandArgs(trailingOnly = TRUE)
SHOW_LABELS <- "--labels" %in% args
tag        <- sub("^--tag=", "", grep("^--tag=", args, value = TRUE))
SUFFIX     <- if (length(tag)) paste0("_", tag[1]) else ""

V2_ROOT   <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
ROOT      <- file.path(V2_ROOT, "real_data", "06_entropy")
IN_TSV    <- file.path(ROOT, "output", paste0("cs_count_by_celltype_4methods", SUFFIX, ".tsv"))
OUT_PNG   <- file.path(ROOT, "output", paste0("cs_per_celltype_4methods", SUFFIX, ".png"))
OUT_COPY  <- file.path(V2_ROOT, "output", "real_data", basename(OUT_PNG))

source(file.path(V2_ROOT, "sim", "_style", "method_palette.R"))
# CASE (real data since 2026-09-29): colour shared with the sim figures
# (sim/_style/panel_helpers_with_case.R); the shared palette file is left intact.
method_levels <- c(method_levels, "case")
method_colors["case"] <- "#E69F00"
method_labels["case"] <- "CASE"
# METHODS (env, comma-separated) picks the series; default the 4 real-data methods.
# "scfm,mv_susie,susie,case,cafeh" renders the exploratory 5-method variant
# (2026-10-06); CAFEH keeps its canonical colour and stays dropped from the manuscript.
panel_methods <- strsplit(Sys.getenv("METHODS", "scfm,mv_susie,susie,case"), ",")[[1]]
# Display order is chronological (SuSiE, CAFEH, mvSuSiE, CASE, scFM)
# and comes from case_levels in method_palette.R, whatever order
# METHODS lists the series in.
stopifnot(all(panel_methods %in% case_levels))
panel_methods <- case_levels[case_levels %in% panel_methods]

# Upset matrix row order (Figure 6C, top -> bottom).
CT_ORDER_X <- c("T4", "T8", "NK", "BIN", "BMem", "MonoC", "MonoNC", "DC", "Plasma")
ct_full <- c(
  T4     = "CD4 T cell",
  T8     = "CD8 T cell",
  NK     = "Natural killer cell",
  Plasma = "Plasma cell",
  BMem   = "Memory B cell",
  BIN    = "Naive B cell",
  MonoC  = "Classical monocyte",
  MonoNC = "Non-classical monocyte",
  DC     = "Dendritic cell"
)

df <- read.delim(IN_TSV, stringsAsFactors = FALSE) %>%
  filter(method %in% panel_methods) %>%
  mutate(method    = factor(method, levels = panel_methods),
         cell_type = factor(ct_full[cell_type], levels = ct_full[CT_ORDER_X]))
stopifnot(!any(is.na(df$cell_type)), nrow(df) == length(panel_methods) * 9)

p <- ggplot(df, aes(x = cell_type, y = n_effects, fill = method)) +
  geom_col(width = 0.8, color = "black", linewidth = 0.2,
           position = position_dodge(width = 0.85)) +
  scale_fill_manual(values = method_colors[panel_methods],
                    labels = method_labels[panel_methods], name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.10))) +
  labs(x = "Cell type", y = "Number of fine-mapped effects") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        legend.position = "inside",
        legend.position.inside = c(0.98, 0.98),
        legend.justification = c("right", "top"),
        legend.key.size = unit(0.4, "cm"),
        legend.background = element_rect(fill = "white", color = NA),
        plot.margin = margin(t = 8, r = 6, b = 4, l = 8))

if (SHOW_LABELS) {
  p <- p + geom_text(aes(label = n_effects),
                     position = position_dodge(width = 0.85),
                     vjust = -0.35, size = 1.8) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15)))
}

ggsave(OUT_PNG, p, width = 16, height = 10.5, units = "cm", dpi = 600, bg = "white")
cat("Wrote", OUT_PNG, "\n")
dir.create(dirname(OUT_COPY), showWarnings = FALSE, recursive = TRUE)
file.copy(OUT_PNG, OUT_COPY, overwrite = TRUE)
cat("Copied to", OUT_COPY, "\n")

cat("\n=== effects per cell type (", if (length(tag)) tag[1] else "consensus", " universe) ===\n", sep = "")
print(tidyr::pivot_wider(df %>% select(cell_type, method, n_effects),
                         names_from = method, values_from = n_effects))
