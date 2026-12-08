#!/bin/bash
#SBATCH --time=2:00:00
#SBATCH --mem=6Gb
#SBATCH --array=1
#SBATCH --partition=main
#SBATCH --account=nmancuso_8

shopt -s nullglob

output_dir="/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/sim_partially_shared"
data_dir="/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G"
tag="cts_strength_1s_final"

mkdir -p "$output_dir"

declare -A metrics=(
    [pip]=pip
    [cs.size]=cs_size
    [acc]=acc
    [fdp]=fdp
)

for pat in "${!metrics[@]}"; do
    out="$output_dir/${tag}_allgenes_sim_results_${metrics[$pat]}.tsv"
    > "$out"
    for f in "$data_dir"/ENSG*/*."${tag}.${pat}.whole.tsv"; do
        tail -n +2 "$f" >> "$out"
    done
    echo "Wrote $out"
done
