# Figure 4 A / B / C in one row at the full journal width (Cell Press 17.4 cm):
#   A = eGene-overlap Venn (set labels carry each method's eGene total; since
#       2026-11-05 each circle's area is proportional to that total, and since
#       2026-11-18 the seven overlap regions are to scale as well --
#       VENN_SCALE_OVERLAPS=0 restores schematic overlaps, VENN_PROPORTIONAL=0
#       three equal circles)
#   B = frequency of PIP > 0.9     C = average credible set size
# Methods SuSiE / mvSuSiE / scFM in the canonical chronological order
# (sim/_style/method_palette.R). No legend (user, 2026-11-04): the method
# colours are keyed by the Venn labels here and by the legends of 4D / 4E.
# Rendered natively at 17.4 cm, so every font size below is the printed size.
# Inputs: 02_egenes/output/egenes_<method>.txt and the aggregate_3panel.py CSVs.
# EGENE_DIR / IN_DIR / OUT_DIR / OUT_NAME overridable from the environment.
# plot_fig4.R sources this file with FIG4_PANELS_ONLY set: the panels are built
# and nothing is written.

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
})

ROOT <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
source(file.path(ROOT, "sim/_style/method_palette.R"))
source(file.path(ROOT, "real_data/02_egenes/scripts/venn_helpers.R"))

EGENE_DIR <- Sys.getenv("EGENE_DIR", file.path(ROOT, "real_data/02_egenes/output"))
IN_DIR    <- Sys.getenv("IN_DIR",    file.path(ROOT, "real_data/06_method_comparison/output"))
OUT_DIR   <- Sys.getenv("OUT_DIR",   file.path(ROOT, "output/real_data"))
OUT_NAME  <- Sys.getenv("OUT_NAME",  "methods_fig4ABC_venn_pip_cs.png")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

fig_methods <- case_levels[case_levels %in% c("susie", "mv_susie", "scfm")]

# ---- Panel A: Venn -----------------------------------------------------------
# cex is relative to the 12 pt device default: labels 7.2 pt bold, counts 6.6 pt.
# In the five-panel figure (plot_fig4.R) the Venn and bar cells are narrower:
# labels 6.2 pt, counts and bar values 6 pt.
narrow    <- exists("FIG4_PANELS_ONLY")
venn_cex  <- if (narrow) c(0.52, 0.50) else c(0.60, 0.55)
bar_value_pt <- if (narrow) 6 else 6.5
v <- egene_venn(EGENE_DIR, fig_methods, cat_cex = venn_cex[1], cex = venn_cex[2], lwd = 1,
                proportional = Sys.getenv("VENN_PROPORTIONAL", "1") == "1",
                scale_overlaps = Sys.getenv("VENN_SCALE_OVERLAPS", "1") == "1")
# Square viewport (side = the shorter cell dimension) so the circles stay round.
venn_sq <- grid::gTree(children = grid::gList(v$grob),
                       vp = grid::viewport(width = grid::unit(1, "snpc"),
                                           height = grid::unit(1, "snpc")))
venn_box <- if (narrow) c(0.05, 0.01, 0.95, 0.94) else c(0.06, 0.045, 0.88, 0.88)
panel_a <- ggdraw() + draw_grob(venn_sq, x = venn_box[1], y = venn_box[2],
                                width = venn_box[3], height = venn_box[4])

# ---- Panels B / C: bars ------------------------------------------------------
prep <- function(path) {
  df <- read.csv(path)
  df$method <- ifelse(df$method == "mvsusie", "mv_susie", df$method)  # aggregator spelling
  df <- df[df$method %in% fig_methods, ]
  stopifnot(setequal(df$method, fig_methods))
  df$method <- factor(df$method, levels = fig_methods)
  df
}
pip_data <- prep(file.path(IN_DIR, "pip_frequency_summary.csv"))
cs_data  <- prep(file.path(IN_DIR, "cs_size_summary.csv"))

bar_panel <- function(df, ycol, ylabel, fmt) {
  ggplot(df, aes(x = method, y = .data[[ycol]], fill = method)) +
    geom_col(width = 0.7) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.25, linewidth = 0.35) +
    geom_text(aes(y = upper, label = sprintf(fmt, .data[[ycol]])),
              vjust = -0.7, size = bar_value_pt / .pt) +
    scale_fill_manual(values = case_colors, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = ylabel) +
    theme_classic(base_size = 8) +
    theme(
      axis.title.y = element_text(size = 8, margin = margin(r = 5)),
      axis.text.y  = element_text(size = 7, colour = "black"),
      axis.text.x  = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line    = element_line(linewidth = 0.4),
      axis.ticks   = element_line(linewidth = 0.4),
      plot.margin  = if (narrow) margin(t = 14, r = 2, b = 8, l = 4) else margin(t = 14, r = 6, b = 8, l = 8)
    )
}
panel_b <- bar_panel(pip_data, "avg_pip_freq", "Frequency of PIP > 0.9",     "%.3f")
panel_c <- bar_panel(cs_data,  "avg_cs_size",  "Average credible set size", "%.1f")

if (!exists("FIG4_PANELS_ONLY")) {
combined <- plot_grid(panel_a, panel_b, panel_c, nrow = 1,
                      rel_widths = c(1.3, 1, 1),
                      labels = c("A", "B", "C"),
                      label_size = 10, label_fontface = "bold",
                      label_x = 0.01, label_y = 1, hjust = 0, vjust = 1.4)

OUT <- file.path(OUT_DIR, OUT_NAME)
ggsave(OUT, combined, width = 17.4, height = 6.4, units = "cm", dpi = 600, bg = "white")
cat("Wrote", OUT, "\n")
print(pip_data[order(pip_data$method), c("method", "avg_pip_freq", "lower", "upper")])
print(cs_data[order(cs_data$method),   c("method", "avg_cs_size",  "lower", "upper")])
}
