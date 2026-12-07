#!/bin/bash
# Concatenate the CASE rerun PREVIEW outputs (docs/sim_case_rerun.md) from
# scratch into the figure folders, under names that do not collide with the
# existing aggregates:
#   <tag>_allgenes_sim_results_case_nullV_{pip,cs_size,acc,fdp}.tsv  (no header,
#       same layout as the _case_ twins; pip has one extra column, case_joint)
#   <tag>_allgenes_sim_results_pip_defs.tsv                          (header)
# Usage: bash concat_case_rerun_preview.sh sweep_k_final|sweep_c_final

shopt -s nullglob

tag="$1"
src="/scratch1/$USER/case_rerun_preview/$tag"
base="/project2/nmancuso_8/users/crui/scfm_analysis_v2/output"
case "$tag" in
    sweep_k_final) output_dir="$base/sim_all_shared" ;;
    sweep_c_final) output_dir="$base/sim_partially_shared" ;;
    *) echo "unknown tag: $tag"; exit 1 ;;
esac

declare -A metrics=(
    [pip]=pip
    [cs.size]=cs_size
    [acc]=acc
    [fdp]=fdp
)

for pat in "${!metrics[@]}"; do
    out="$output_dir/${tag}_allgenes_sim_results_case_nullV_${metrics[$pat]}.tsv"
    > "$out"
    n=0
    for f in "$src"/*."${tag}.case_nullV.${pat}.tsv"; do
        tail -n +2 "$f" >> "$out"
        n=$((n + 1))
    done
    echo "Wrote $out ($n files, $(wc -l < "$out") rows)"
done

out="$output_dir/${tag}_allgenes_sim_results_pip_defs.tsv"
files=("$src"/*."${tag}.pip_defs.tsv")
head -1 "${files[0]}" > "$out"
for f in "${files[@]}"; do
    tail -n +2 "$f" >> "$out"
done
echo "Wrote $out (${#files[@]} files, $(($(wc -l < "$out") - 1)) rows)"
