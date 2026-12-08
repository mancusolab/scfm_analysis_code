# 5-method (4 canonical + CASE) cts_strength_1s_final figure. Same faceted 2x2
# layout as compare_methods_cts_strength_1s_final.R; separate output file.

STYLE_DIR <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style"
source(file.path(STYLE_DIR, "method_palette.R"))
source(file.path(STYLE_DIR, "fig_theme.R"))
source(file.path(STYLE_DIR, "faceted_with_case.R"))

render_sweep_faceted_with_case(
  output_dir = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/sim_partially_shared",
  base_tag   = "cts_strength_1s_final",
  meta_kind  = "cts",
  x_var      = "cts_scale",
  x_label    = "Cell-type-specific\neffect scale",   # two lines: one line clips on the narrow right column at base_size 16
  out_name   = "sim_cts_strength_1s_final_with_case.png",
  width_cm   = 22, height_cm = 18,   # §9.2.2 (2026-10-25): base_size 16 + 18 cm height, matching the me_sweep_{k,c} combiner inputs
  base_size  = 16
)
