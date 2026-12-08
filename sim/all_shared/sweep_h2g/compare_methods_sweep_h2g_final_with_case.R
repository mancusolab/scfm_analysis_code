# 5-method (with CASE) sweep_h2g_final figure: canonical 4 (scFM/mvSuSiE/CAFEH/SuSiE)
# + CASE. Separate script + separate output (sim_sweep_h2g_final_with_case.png); does
# NOT touch compare_methods_sweep_h2g_final.R or the canonical 4-method main figure.

STYLE_DIR <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style"
source(file.path(STYLE_DIR, "method_palette.R"))
source(file.path(STYLE_DIR, "fig_theme.R"))
source(file.path(STYLE_DIR, "panel_helpers.R"))
source(file.path(STYLE_DIR, "panel_helpers_with_case.R"))

output_dir  <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/sim_all_shared"
sweep_tag   <- "sweep_h2g_final"
panel_dir   <- file.path(output_dir, paste0(sweep_tag, "_with_case_panels"))
x_var       <- "h2g"
x_label     <- "Per-cell-type heritability"
x_transform <- function(s) as.numeric(sub("\\[\\s*([^,]+).*", "\\1", s))

p1 <- plot_pip_panel_case(output_dir,         sweep_tag, x_var, x_label, x_transform)
p2 <- plot_cs_size_panel_case(output_dir,     sweep_tag, x_var, x_label, x_transform)
p3 <- plot_calibration_panel_case(output_dir, sweep_tag, x_var, x_label, x_transform)
p4 <- plot_fdp_panel_case(output_dir,         sweep_tag, x_var, x_label, x_transform,
                               fdr_per_signal = TRUE)  # SuSiE / CASE CS FDR per signal (2026-10-25, MASTER section 9.1)

# --- panel 5: cell type power (MASTER section 9.1) --
# Pre-aggregated by sim/all_shared/score_celltype_power_supp.py from the
# ctact_sweeph2g campaign (run_ctact_{python,r}_sweep_h2g.sh -> concat_ctact_sweep_h2g.sh).
results_dir <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/results/sim_all_shared"
p5 <- plot_ct_power_panel_case(results_dir, x_var, x_label, x_transform)

# --- 2 x 3 combiner, bottom-right slot blank (the overspec_L arrangement) ------
# Row 1: PIP, CS size, CS coverage; row 2: CS FDR, cell type power, blank.
# Legend from p1 (all five methods), below the grid.
strip_legend <- function(p) p + theme(legend.position = "none")
legend <- get_legend(
  p1 + theme(legend.position   = "bottom",
             legend.direction  = "horizontal",
             legend.box.margin = margin(0, 0, 0, 0))
)
plots_combined <- plot_grid(
  strip_legend(p1), strip_legend(p2), strip_legend(p3),
  strip_legend(p4), strip_legend(p5), NULL,
  nrow = 2, ncol = 3, align = "hv"
)
final_plot <- plot_grid(plots_combined, legend, ncol = 1, rel_heights = c(1, 0.10))
final_plot <- ggdraw() + draw_plot(final_plot) +
  theme(plot.background = element_rect(fill = "white", color = NA))

out_path <- file.path(output_dir, paste0("sim_", sweep_tag, "_with_case.png"))
# 24 x 16 cm at 600 dpi, as overspec_L / Figure 2 panel B (MASTER section 9.2.2).
ggsave(out_path, final_plot, width = 24, height = 16, units = "cm", dpi = 600)

dir.create(panel_dir, showWarnings = FALSE, recursive = TRUE)
for (pp in list(list(p1, "panel1_pip.png"), list(p2, "panel2_cs_size.png"),
                list(p3, "panel3_coverage.png"), list(p4, "panel4_fdp.png"),
                list(p5, "panel5_ct_power.png"))) {
  ggsave(file.path(panel_dir, pp[[2]]), pp[[1]],
         width = 8, height = 8, units = "cm", dpi = 300)
}
cat("Wrote", out_path, "\n")
