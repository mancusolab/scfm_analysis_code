# Figure 4, all five panels in one figure at the full journal width (Cell Press
# 17.4 cm):
#   top row    A = eGene-overlap Venn, B = frequency of PIP > 0.9,
#              C = average credible set size, D = annotation enrichment forest
#   bottom row E = number of fine-mapped effects per cell type (left)
#              F = FinnGen replication of the lead SNPs: credible sets
#              replicated and not replicated per cell type and method (eight
#              cell type panels in two rows, free y axes; right)
#   one method legend under F.
# A-E are built by plot_fig4_ABC.R and plot_fig4_DE.R, F by
# experiments/finngen_replication/scripts/plot_replication_counts_per_celltype_methods.R
# (inputs in experiments/finngen_replication/output/replication/), all sourced
# here with FIG4_PANELS_ONLY set; data and colours are theirs. For A-E the
# environment overrides (EGENE_DIR, IN_DIR, SUSIE_TSV, PER_GENE_TSV,
# SCFM_EGENES, ENRICH_TSV, CT_LABELS, DROP_ANNO, ...) apply unchanged.
# Rendered natively at 17.4 cm, so every font size is the printed size.
# OUT_DIR / FIG4_OUT_NAME overridable from the environment.

FIG4_PANELS_ONLY <- TRUE
SCRIPT_DIR <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/08_method_comparison/scripts"
source(file.path(SCRIPT_DIR, "plot_fig4_ABC.R"))
source(file.path(SCRIPT_DIR, "plot_fig4_DE.R"))

lab <- function(...) plot_grid(..., label_size = 10, label_fontface = "bold",
                               label_x = 0.01, label_y = 1, hjust = 0, vjust = 1.4)

# B, C and D share plot-area top and bottom. The forest plot gets the widest
# cell: its annotation labels take about half of it.
top <- lab(panel_a, panel_b, panel_c,
           # x title right-aligned: it is wider than the plot area and runs
           # leftwards under the annotation labels.
           panel_enrich + theme(axis.text.y  = element_text(size = 6.5),
                                axis.title.x = element_text(hjust = 1),
                                plot.margin  = margin(t = 14, r = 6, b = 2, l = 4)),
           nrow = 1, rel_widths = c(4.3, 3.4, 3.4, 6.3),
           align = "h", axis = "tb", labels = c("A", "B", "C", "D"))
# F: sourced in its own environment (it reuses the names ROOT and df). Text
# sizes follow A-E; the method keys are left to the shared legend, the
# replicated / not replicated keys stay on top of the panel.
rep_env <- new.env()
source(file.path(ROOT, "real_data/experiments/finngen_replication/scripts",
                 "plot_replication_counts_per_celltype_methods.R"), local = rep_env)
panel_rep <- rep_env$p + guides(fill = "none") +
  theme(text         = element_text(size = 8),
        axis.title.y = element_text(size = 8, margin = margin(r = 5)),
        axis.text.y  = element_text(size = 7, colour = "black"),
        axis.line    = element_line(linewidth = 0.4),
        axis.ticks   = element_line(linewidth = 0.4),
        strip.text   = element_text(size = 8, colour = "black"),
        legend.text  = element_text(size = 8),
        legend.key.size = unit(0.34, "cm"),
        legend.key.spacing.x = unit(0.25, "cm"),
        panel.spacing.x = unit(0.1, "cm"),
        legend.box.spacing = unit(0.05, "cm"),
        plot.margin  = margin(t = 14, r = 4, b = 2, l = 6))
# In F the counts are written vertically: a four-digit count is wider than a bar.
bottom <- lab(panel_effects + coord_cartesian(clip = "off"), panel_rep,
              nrow = 1, rel_widths = c(8.4, 9.0), labels = c("E", "F"),
              # E's x axis and the x axes of F's lower panels on one line
              align = "h", axis = "b")
combined <- plot_grid(top, bottom, method_legend, ncol = 1,
                      rel_heights = c(6.4, 7.6, 0.6))

OUT <- file.path(OUT_DIR, Sys.getenv("FIG4_OUT_NAME", "methods_fig4_combined.png"))
ggsave(OUT, combined, width = 17.4, height = 14.6, units = "cm", dpi = 600, bg = "white")
cat("Wrote", OUT, "\n")
