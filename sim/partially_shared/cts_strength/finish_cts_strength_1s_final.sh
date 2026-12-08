#!/bin/bash
#SBATCH --job-name=cts1s_finish
#SBATCH --partition=main
#SBATCH --account=nmancuso_8
#SBATCH --time=1:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --output=/scratch1/%u/tmp/cts1s_logs/finish_%j.out
# Stage 3 + 4 for cts_strength_1s_final: concat the
# 4-method, CASE and locked-rescore per-gene tables, then render the 5-method
# figure. Submitted with --dependency=afterok:<mvsusie>:<case>:<rescore>.
set -euo pipefail
ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2
S=$ROOT/sim/partially_shared/cts_strength
export TMPDIR=/scratch1/$USER/tmp; mkdir -p "$TMPDIR"
bash "$S/concat_cts_strength_1s_final.sh"
bash "$S/concat_CASE_cts_strength_1s_final.sh"
bash "$ROOT/sim/_case/concat_rescore_susie_cafeh.sh" cts_strength_1s_final
for f in pip cs_size acc fdp case_pip case_cs_size case_acc case_fdp pip_defs susie_cs_size_signal; do
  t=$ROOT/output/sim_partially_shared/cts_strength_1s_final_allgenes_sim_results_$f.tsv
  printf "%-28s %s rows\n" "$f" "$(wc -l < "$t")"
done
bash "$S/run_plot_cts_strength_1s_final_with_case.sh"
