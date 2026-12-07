#!/bin/bash
# Merge the locked SuSiE / CAFEH scoring (sim/_case/rescore_susie_cafeh.py)
# from scratch into the figure folder of a sweep, next to its aggregates:
#   <tag>_allgenes_sim_results_pip_defs.tsv              (header)
#   <tag>_allgenes_sim_results_susie_cs_size_signal.tsv  (header)
# Usage: bash concat_rescore_susie_cafeh.sh <sweep_tag>

shopt -s nullglob

tag="$1"
src="/scratch1/$USER/locked_rescore/$tag"
base="/project2/nmancuso_8/users/crui/scfm_analysis_v2/output"
case "$tag" in
    sweep_N_final|sweep_L_final|sweep_h2g_final|sweep_rho_g_final|sweep_rho_e_final|sweep_k_final|overspec_L_final)
        output_dir="$base/sim_all_shared" ;;
    sweep_c_final|cts_strength_final|cts_strength_1s_final)
        output_dir="$base/sim_partially_shared" ;;
    mixed_effects|me_sweep_c_final|me_sweep_k_final)
        output_dir="$base/sim_mixed_effects" ;;
    *) echo "unknown tag: $tag"; exit 1 ;;
esac

for kind in pip_defs susie_cs_size_signal; do
    files=("$src"/*."${tag}.${kind}.tsv")
    [ "${#files[@]}" -gt 0 ] || { echo "no ${kind} files in $src"; exit 1; }
    out="$output_dir/${tag}_allgenes_sim_results_${kind}.tsv"
    head -1 "${files[0]}" > "$out"
    for f in "${files[@]}"; do
        tail -n +2 "$f" >> "$out"
    done
    echo "Wrote $out (${#files[@]} files, $(($(wc -l < "$out") - 1)) rows)"
done
