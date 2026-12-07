# Figure 4 D / E in one row at the full journal width (Cell Press 17.4 cm):
#   D = functional-annotation enrichment odds ratio, SuSiE / mvSuSiE / scFM
#       (forest plot, annotations on the y axis; meta_analyze.py output; the
#       three least-enriched of the 17 annotations are not drawn, see DROP_ANNO)
#   E = number of fine-mapped effects per cell type, SuSiE / mvSuSiE / scFM
#       (universe = the 3,139 scFM eGenes for all three methods). mvSuSiE added
#       2026-11-05 (user): one count = one (credible set, cell type) pair at
#       per-set lfsr <= 0.01, read from the per-gene table behind the five-method
#       supplementary panel and summed over the scFM eGenes.
# Panel order set 2026-12-03 (user): enrichment left (D), effect counts right (E).
# Method order and colours from sim/_style/method_palette.R (chronological);
# in D the three estimates per annotation read top to bottom in that order.
# ONE method legend for the row, centred under D and E (user, 2026-11-04): the
# three plotted methods as colour keys; it also serves panels A-C, which carry
# no legend of their own.
# Rendered natively at 17.4 cm, so every font size below is the printed size.
# SCFM_TSV / SUSIE_TSV / PER_GENE_TSV / SCFM_EGENES / ENRICH_TSV / OUT_DIR /
# OUT_NAME / CT_LABELS (short | full) overridable from the environment.
# plot_fig4.R sources this file with FIG4_PANELS_ONLY set: the panels and the
# legend are built and nothing is written.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(cowplot)
})

ROOT <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
source(file.path(ROOT, "sim/_style/method_palette.R"))

SCFM_TSV   <- Sys.getenv("SCFM_TSV",   file.path(ROOT, "real_data/06_entropy/output/effect_celltype_membership.tsv"))
SUSIE_TSV  <- Sys.getenv("SUSIE_TSV",  file.path(ROOT, "real_data/06_entropy/output/susie_cs_count_by_celltype.tsv"))
PER_GENE_TSV <- Sys.getenv("PER_GENE_TSV", file.path(ROOT, "real_data/06_entropy/output/cs_per_gene_by_celltype_4methods_union5.tsv"))
SCFM_EGENES  <- Sys.getenv("SCFM_EGENES",  file.path(ROOT, "real_data/04_egenes/output/egenes_scfm.txt"))
ENRICH_TSV <- Sys.getenv("ENRICH_TSV", file.path(ROOT, "real_data/05_enrichment/output/meta_enrichment_by_method_anno.tsv"))
OUT_DIR    <- Sys.getenv("OUT_DIR",    file.path(ROOT, "output/real_data"))
OUT_NAME   <- Sys.getenv("OUT_NAME",   "methods_fig4DE_effects_enrichment.png")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

d_methods <- case_levels[case_levels %in% c("susie", "mv_susie", "scfm")]
e_methods <- case_levels[case_levels %in% c("susie", "mv_susie", "scfm")]

base_theme <- theme_classic(base_size = 8) +
  theme(axis.title = element_text(size = 8),
        axis.text  = element_text(size = 7, colour = "black"),
        axis.line  = element_line(linewidth = 0.4),
        axis.ticks = element_line(linewidth = 0.4))

# ---- Panel D: effects per cell type, SuSiE / mvSuSiE / scFM ------------------
CT_ORDER <- c("T4", "T8", "NK", "Plasma", "BMem", "BIN", "MonoC", "MonoNC", "DC")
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
# Short cell-type codes on the axis (user, 2026-11-16), as in Figures 6 B / C,
# 8 and 9. CT_LABELS=full restores the full English names.
if (Sys.getenv("CT_LABELS", "short") == "short") ct_full <- setNames(CT_ORDER, CT_ORDER)
memb  <- read.delim(SCFM_TSV, stringsAsFactors = FALSE)
susie <- read.delim(SUSIE_TSV, stringsAsFactors = FALSE)
stopifnot(setequal(susie$cell_type, CT_ORDER))
# Per-(gene, method, cell type) counts of the five-method panel, cut down to the
# scFM eGenes: a gene mvSuSiE did not call counts 0.
scfm_egenes <- readLines(SCFM_EGENES)
scfm_egenes <- scfm_egenes[nzchar(scfm_egenes)]
per_gene <- read.delim(PER_GENE_TSV, stringsAsFactors = FALSE)
per_gene <- per_gene[per_gene$gene %in% scfm_egenes, ]
count_by_ct <- function(m) {
  sub <- per_gene[per_gene$method == m, ]
  stopifnot(setequal(sub$gene, scfm_egenes))
  as.integer(tapply(sub$n_effects, sub$cell_type, sum)[CT_ORDER])
}
d_df <- bind_rows(
  data.frame(method = "scfm",  cell_type = CT_ORDER,
             n_effects = as.integer(colSums(memb[, paste0("m_", CT_ORDER)]))),
  data.frame(method = "mv_susie", cell_type = CT_ORDER,
             n_effects = count_by_ct("mv_susie")),
  data.frame(method = "susie", cell_type = CT_ORDER,
             n_effects = as.integer(susie$n_cs[match(CT_ORDER, susie$cell_type)]))
)
# Same universe for all three: the per-gene table must give back the scFM and
# SuSiE bars that come from their own files.
for (m in c("scfm", "susie"))
  stopifnot(identical(count_by_ct(m), d_df$n_effects[d_df$method == m]))
d_df <- d_df %>%
  mutate(method    = factor(method, levels = d_methods),
         cell_type = factor(ct_full[cell_type], levels = ct_full[CT_ORDER]))

panel_effects <- ggplot(d_df, aes(x = cell_type, y = n_effects, fill = method)) +
  geom_col(width = 0.82, colour = "black", linewidth = 0.15,
           position = position_dodge(width = 0.86)) +
  # Counts written vertically: a 4-digit label is wider than a bar at this size.
  geom_text(aes(label = format(n_effects, big.mark = ",", trim = TRUE)),
            position = position_dodge(width = 0.86),
            angle = 90, hjust = -0.12, vjust = 0.5, size = 6 / .pt) +
  scale_fill_manual(values = case_colors[d_methods], labels = case_labels[d_methods]) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.16))) +
  labs(x = "Cell type", y = "Number of fine-mapped effects") +
  base_theme +
  theme(axis.text.x  = element_text(angle = 40, hjust = 1, vjust = 1),
        axis.title.x = element_text(margin = margin(t = 7)),
        axis.title.y = element_text(margin = margin(r = 5)),
        legend.position = "none",
        plot.margin = margin(t = 16, r = 6, b = 2, l = 6))

# ---- Panel E: annotation enrichment, SuSiE / mvSuSiE / scFM ------------------
anno_full <- c(
  Coding_UCSC              = "Coding (UCSC)",
  Conserved_LindbladToh    = "Conserved (Lindblad-Toh)",
  DGF_ENCODE               = "DGF (ENCODE)",
  DHS_Trynka               = "DHS (Trynka)",
  Enhancer_Andersson       = "Enhancer (Andersson)",
  Enhancer_Hoffman         = "Enhancer (Hoffman)",
  H3K27ac_Hnisz            = "H3K27ac (Hnisz)",
  H3K4me1_Trynka           = "H3K4me1 (Trynka)",
  H3K4me3_Trynka           = "H3K4me3 (Trynka)",
  H3K9ac_Trynka            = "H3K9ac (Trynka)",
  Intron_UCSC              = "Intron (UCSC)",
  PromoterFlanking_Hoffman = "Promoter flanking (Hoffman)",
  Promoter_UCSC            = "Promoter (UCSC)",
  Promoter_UCSC.extend.500 = "Promoter, 500 bp flank (UCSC)",
  TSS_Hoffman              = "TSS (Hoffman)",
  UTR_3_UCSC               = "3′ UTR (UCSC)",
  UTR_5_UCSC               = "5′ UTR (UCSC)"
)
e_df <- read.delim(ENRICH_TSV, stringsAsFactors = FALSE)
e_df$method <- ifelse(e_df$method == "mvsusie", "mv_susie", e_df$method)  # aggregator spelling
e_df <- e_df[e_df$method %in% e_methods, ]
stopifnot(all(e_df$anno %in% names(anno_full)),
          nrow(e_df) == length(e_methods) * length(anno_full))
# The three least-enriched annotations are left out of the panel (user,
# 2026-11-04) so that E's plot area can match D's height and the two x axes sit
# on one line; all 17 stay in the supplementary table. DROP_ANNO="" shows all.
drop_anno <- strsplit(Sys.getenv("DROP_ANNO", "H3K4me1_Trynka,H3K27ac_Hnisz,Intron_UCSC"), ",")[[1]]
stopifnot(all(drop_anno %in% e_df$anno))
e_df <- e_df[!e_df$anno %in% drop_anno, ]
# Annotations ordered by mean odds ratio across the three methods (largest on top).
anno_order <- e_df %>% group_by(anno) %>%
  summarise(mean_or = mean(meta_or), .groups = "drop") %>% arrange(mean_or) %>% pull(anno)
e_df <- e_df %>%
  mutate(method = factor(method, levels = e_methods),
         anno   = factor(anno_full[anno], levels = anno_full[anno_order]))

dodge <- position_dodge(width = 0.72)
panel_enrich <- ggplot(e_df, aes(x = meta_or, y = anno, colour = method,
                            # dodge fills bottom-up: reversed group puts SuSiE on top
                            group = factor(method, levels = rev(e_methods)))) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
  geom_errorbar(aes(xmin = ci_lower, xmax = ci_upper), orientation = "y",
                width = 0, linewidth = 0.4, position = dodge) +
  geom_point(size = 1.0, position = dodge) +
  scale_colour_manual(values = case_colors[e_methods], labels = case_labels[e_methods]) +
  scale_x_log10(breaks = c(1, 3, 10, 30)) +
  # Two lines: on one line the title is wider than the forest plot's area at equal panel widths.
  labs(x = "Odds ratio\n(95% confidence interval)", y = NULL) +
  base_theme +
  theme(legend.position = "none",
        plot.margin = margin(t = 16, r = 8, b = 2, l = 16))

# ---- Shared legend: the three plotted methods, colour keys ---------------------
# Built from a dummy plot (bars and points; cowplot, not patchwork).
legend_plot <- ggplot(data.frame(method = factor(e_methods, levels = e_methods), y = 1),
                      aes(x = method, y = y, fill = method)) +
  geom_col(colour = "black", linewidth = 0.15) +
  scale_fill_manual(values = case_colors[e_methods], labels = case_labels[e_methods],
                    name = "Method") +
  theme_classic(base_size = 8) +
  theme(legend.position   = "bottom",
        legend.direction  = "horizontal",
        legend.title      = element_text(size = 8, margin = margin(r = 6)),
        legend.text       = element_text(size = 8),
        legend.key.size   = unit(0.34, "cm"),
        legend.key.spacing.x = unit(0.25, "cm"),
        legend.margin     = margin(0, 0, 0, 0))
method_legend <- get_plot_component(legend_plot, "guide-box-bottom")

if (!exists("FIG4_PANELS_ONLY")) {
# align / axis: D and E share the same plot-area top and bottom, so their
# x axes are on one horizontal line.
# The effects panel holds three bars per cell type: equal widths keep its
# vertical count labels (6 pt) clear of one another.
panels <- plot_grid(panel_enrich, panel_effects, nrow = 1, rel_widths = c(1, 1),
                    align = "h", axis = "tb",
                    labels = c("D", "E"),
                    label_size = 10, label_fontface = "bold",
                    label_x = 0.01, label_y = 1, hjust = 0, vjust = 1.4)
combined <- plot_grid(panels, method_legend, ncol = 1, rel_heights = c(9.0, 0.6))

OUT <- file.path(OUT_DIR, OUT_NAME)
ggsave(OUT, combined, width = 17.4, height = 9.6, units = "cm", dpi = 600, bg = "white")
cat("Wrote", OUT, "\n")
print(tidyr::pivot_wider(d_df, names_from = method, values_from = n_effects))
}
