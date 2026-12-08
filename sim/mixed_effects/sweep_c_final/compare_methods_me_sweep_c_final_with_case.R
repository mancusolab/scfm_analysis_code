# 5-method (4 canonical + CASE) me_sweep_c_final figure. Same faceted 2x2 layout
# as compare_methods_me_sweep_c_final.R; separate output file.

STYLE_DIR <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style"
source(file.path(STYLE_DIR, "method_palette.R"))
source(file.path(STYLE_DIR, "fig_theme.R"))
source(file.path(STYLE_DIR, "faceted_with_case.R"))

render_sweep_faceted_with_case(
  output_dir = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/sim_mixed_effects",
  base_tag   = "me_sweep_c_final",
  meta_kind  = "me",
  x_var      = "n_cts",
  x_label    = "Number of cell-type-\nspecific effects",
  out_name   = "sim_me_sweep_c_final_with_case.png",
  width_cm   = 22, height_cm = 18,   # 18 (was 16) so the square panels are wide enough for the "Cell-type-specific" strip at base_size 16
  base_size  = 16   # §9.2.2: combined A|B at 17.4 cm needs ticks ≥ 6 pt (f ≈ 0.48)
)
