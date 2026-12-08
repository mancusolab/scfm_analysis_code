#!/bin/bash
#SBATCH --time=2:00:00
#SBATCH --mem=6Gb
#SBATCH --array=1
#SBATCH --partition=conti

# Stage 3 -- concatenate per-gene 4-method metric files for overspec_L_final
# into one headerless TSV per metric (column names are supplied by the
# Stage 4 R script, which overrides the shared positional layouts to add
# the L_sim / L_infer pair).

shopt -s nullglob

output_dir="/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/sim_all_shared"
data_dir="/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G"
tag="overspec_L_final"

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
