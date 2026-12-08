#!/bin/bash
# Finisher for the overspec_L cell-type-activity campaign: concat -> row-count
# check -> score -> label guard -> render the six-panel figure. Submit with
# --dependency=afterok on the R array; safe to rerun by hand on debug.
#SBATCH --job-name=finish_ctact_overspecL
#SBATCH --partition=debug
#SBATCH --time=0:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --account=nmancuso_8
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/all_shared/overspec_L/logs/finish_ctact_overspecL_%j.out

set -euo pipefail
ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2
PY=/home1/crui/anaconda3/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

echo "== concat"
bash "$ROOT/sim/all_shared/overspec_L/concat_ctact_overspec_L.sh"
n=$(($(wc -l < "$ROOT/results/sim_all_shared/sweep_overspec_L_ct_activity_allgenes.tsv") - 1))
exp=$((200 * 4 * 9 * 5))
if [ "$n" -ne "$exp" ]; then
  echo "overspec_L: data_rows=$n, expected $exp -- incomplete campaign, stopping" >&2
  exit 2
fi
echo "== score (x = L_infer)"
"$PY" "$ROOT/sim/all_shared/score_celltype_power_supp.py" overspec_L L_infer

module purge
module load gcc/13.3.0
module load r/4.4.2
bash "$ROOT/sim/_style/check_fdr_labels.sh"
echo "== render"
Rscript "$ROOT/sim/all_shared/overspec_L/compare_methods_overspec_L_final_with_case.R"
echo "finish_ctact_overspec_L: done"
