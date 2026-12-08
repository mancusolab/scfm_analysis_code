#!/bin/bash
#SBATCH --time=2:00:00
#SBATCH --mem=6Gb
#SBATCH --array=1
#SBATCH --partition=conti

# Concatenate per-gene CASE metric files for sweep_rho_g_final into one TSV per metric.
# Output names carry a _case suffix so they sit alongside the 4-method
# aggregates without clobbering them.

shopt -s nullglob

output_dir="/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/sim_all_shared"
data_dir="/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G"
tag="sweep_rho_g_final"

mkdir -p "$output_dir"

declare -A metrics=(
    [pip]=pip
    [cs.size]=cs_size
    [acc]=acc
    [fdp]=fdp
)

for pat in "${!metrics[@]}"; do
    out="$output_dir/${tag}_allgenes_sim_results_case_${metrics[$pat]}.tsv"
    > "$out"
    for f in "$data_dir"/ENSG*/*."${tag}.case.${pat}.tsv"; do
        tail -n +2 "$f" >> "$out"
    done
    echo "Wrote $out"
done
