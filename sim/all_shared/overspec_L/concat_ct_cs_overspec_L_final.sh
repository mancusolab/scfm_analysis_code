#!/bin/bash
#SBATCH --time=0:30:00
#SBATCH --mem=2Gb
#SBATCH --array=1
#SBATCH --partition=conti

# Stage 3c -- concatenate the Stage 2c per-cell-type CS count files
# (SuSiE .ct_cs.tsv, CASE .case.ct_cs.tsv) into headerless aggregates.
# Column layout (.ct_cs_cols in the Stage 4 R script):
#   Method, <11 meta>, n_ct_nonempty, n_cs_total, cs_per_nonempty_ct

shopt -s nullglob
output_dir="/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/sim_all_shared"
data_dir="/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G"
tag="overspec_L_final"

out="$output_dir/${tag}_allgenes_sim_results_ct_cs.tsv"
> "$out"
for f in "$data_dir"/ENSG*/*."${tag}.ct_cs.tsv"; do tail -n +2 "$f" >> "$out"; done
echo "Wrote $out ($(wc -l < "$out") rows)"

out="$output_dir/${tag}_allgenes_sim_results_case_ct_cs.tsv"
> "$out"
for f in "$data_dir"/ENSG*/*."${tag}.case.ct_cs.tsv"; do tail -n +2 "$f" >> "$out"; done
echo "Wrote $out ($(wc -l < "$out") rows)"
