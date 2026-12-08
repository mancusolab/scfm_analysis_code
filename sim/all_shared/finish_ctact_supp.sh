#!/bin/bash
# Finisher for the five supplementary cell-type-activity campaigns (MASTER
# section 9.1): concat -> score -> label guard ->
# render the five 2 x 3 sweep figures. Submit with --dependency=afterok on the
# ten ctact arrays; safe to rerun by hand on debug.
#SBATCH --job-name=finish_ctact_supp
#SBATCH --partition=debug
#SBATCH --time=0:45:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --account=nmancuso_8
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/all_shared/sweep_N/logs/finish_ctact_supp_%j.out

set -euo pipefail
ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2
PY=/home1/crui/anaconda3/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

declare -A XCOL=([N]=N [L]=L [h2g]=h2g [rho_g]=rho_g [rho_e]=rho_y)
declare -A NLINES=([N]=3 [L]=3 [h2g]=3 [rho_g]=4 [rho_e]=4)

for s in N L h2g rho_g rho_e; do
  echo "== concat sweep_$s"
  bash "$ROOT/sim/all_shared/sweep_$s/concat_ctact_sweep_$s.sh"
  n=$(($(wc -l < "$ROOT/results/sim_all_shared/sweep_${s}_ct_activity_allgenes.tsv") - 1))
  exp=$((200 * NLINES[$s] * 9 * 5))
  if [ "$n" -ne "$exp" ]; then
    echo "sweep_$s: data_rows=$n, expected $exp -- incomplete campaign, stopping" >&2
    exit 2
  fi
  echo "== score sweep_$s (x = ${XCOL[$s]})"
  "$PY" "$ROOT/sim/all_shared/score_celltype_power_supp.py" "$s" "${XCOL[$s]}"
done

module purge
module load gcc/13.3.0
module load r/4.4.2
bash "$ROOT/sim/_style/check_fdr_labels.sh"
for s in N L h2g rho_g rho_e; do
  echo "== render sweep_$s"
  Rscript "$ROOT/sim/all_shared/sweep_$s/compare_methods_sweep_${s}_final_with_case.R"
done
echo "finish_ctact_supp: done"
