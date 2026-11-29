# Supplementary Figure S17: scFM enrichment stratified by sharing class (user,
# 2026-11-11). Forest plot in the style of panel E (plot_fig4_DE.R): annotation
# on the y axis, one estimate per sharing class (shared / partially shared /
# cell type specific; colours of Figure 6A, plot_upset_celltype.R), read top to
# bottom in that order. Genes with credible sets in more than one class are not
# in the data (meta_by_sharing_class.py). All 17 annotations, ordered as the
# pooled estimate. Native 11.4 cm (Cell Press 1.5 column).
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

ROOT <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
IN_TSV  <- Sys.getenv("IN_TSV",  file.path(ROOT, "real_data/05_enrichment/output/sharing_class/meta_enrichment_by_sharing_class.tsv"))
OUT_PNG <- Sys.getenv("OUT_PNG", file.path(ROOT, "real_data/05_enrichment/output/sharing_class/enrichment_OR_scfm_by_sharing_class.png"))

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
classes <- c("shared", "partial", "CTS")
class_col <- c(shared = "#4ECDC4", partial = "#F4A261", CTS = "#FF6B6B")

d <- read.delim(IN_TSV, stringsAsFactors = FALSE)
stopifnot(all(d$anno %in% names(anno_full)))
anno_order <- d %>% filter(sharing_class == "all") %>% arrange(meta_or) %>% pull(anno)
n_class <- d %>% filter(sharing_class %in% classes) %>% distinct(sharing_class, n_genes_class)
n_of <- setNames(n_class$n_genes_class, n_class$sharing_class)
class_lab <- c(
  shared  = sprintf("Shared (%s genes)", format(n_of[["shared"]], big.mark = ",")),
  partial = sprintf("Partially shared (%s genes)", format(n_of[["partial"]], big.mark = ",")),
  CTS     = sprintf("Cell type specific (%s genes)", format(n_of[["CTS"]], big.mark = ","))
)
d <- d %>% filter(sharing_class %in% classes) %>%
  mutate(sharing_class = factor(sharing_class, levels = classes),
         anno = factor(anno_full[anno], levels = anno_full[anno_order]))

dodge <- position_dodge(width = 0.72)
p <- ggplot(d, aes(x = meta_or, y = anno, colour = sharing_class,
                   # dodge fills bottom-up: reversed group puts "shared" on top
                   group = factor(sharing_class, levels = rev(classes)))) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
  geom_errorbar(aes(xmin = ci_lower, xmax = ci_upper), orientation = "y",
                width = 0, linewidth = 0.4, position = dodge) +
  geom_point(size = 1.0, position = dodge) +
  scale_colour_manual(values = class_col, labels = class_lab, name = NULL) +
  scale_x_log10(breaks = c(0.3, 1, 3, 10, 30, 100)) +
  labs(x = "Odds ratio (95% confidence interval)", y = NULL) +
  theme_classic(base_size = 8) +
  theme(axis.title = element_text(size = 8),
        axis.text  = element_text(size = 7, colour = "black"),
        axis.line  = element_line(linewidth = 0.4),
        axis.ticks = element_line(linewidth = 0.4),
        legend.position = "bottom",
        legend.direction = "vertical",
        legend.text = element_text(size = 7),
        legend.key.size = unit(0.32, "cm"),
        legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(t = 6, r = 8, b = 4, l = 6))

ggsave(OUT_PNG, p, width = 11.4, height = 11.5, units = "cm", dpi = 600, bg = "white")
cat("Wrote", OUT_PNG, "\n")
