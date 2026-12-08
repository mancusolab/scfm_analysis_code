"""Combine the mixed-effects-2 (sweep_c) illustration with the 5-method (with-CASE) sim figure,
side by side (A | B). Recipe and geometry live in
sim/_style/combine_illustration_sim.py (shared by sweep_k, sweep_c and
cts_strength_1s so all three figures share one layout).

Output: sim_me_sweep_c_final_with_case_combined.png.
"""
import sys
sys.path.insert(0, "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style")
from combine_illustration_sim import ROOT, combine

combine(
    illustration_path = f"{ROOT}/figures/illustrations/d_mixed_effects2.png",
    sim_fig_path      = f"{ROOT}/output/sim_mixed_effects/sim_me_sweep_c_final_with_case.png",
    output_path       = f"{ROOT}/output/sim_mixed_effects/sim_me_sweep_c_final_with_case_combined.png",
)
