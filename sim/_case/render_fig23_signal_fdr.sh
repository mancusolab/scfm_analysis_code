#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=main
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --job-name=fig23_signal_fdr
#SBATCH --output=/scratch1/%u/case_diagnostic_logs/fig23_signal_fdr-%j.out

# Staged Figures 2 and 3 with the credible-set FDR of SuSiE and CASE scored per
# signal (docs/sim_case_rerun.md, 2026-09-30). Run after both
# run_cs_size_preview.sh arrays (TAG = sweep_k_final, sweep_c_final) have
# rewritten the per-gene *.cs_size_signal.tsv files with the has_causal column:
#   1. merge them into output/<dir>/<tag>_allgenes_sim_results_cs_size_signal.tsv
#   2. render the sim blocks (SHOW_PREV=0) and the combined A|B figures
# Writes only the STAGED alternatives under output/; figures/ is not touched.
# The per-set-FDR versions are kept in output/<dir>/_per_set_fdr_2026-09-28/.

set -euo pipefail
ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2
export TMPDIR=/scratch1/$USER/tmp; mkdir -p "$TMPDIR"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

module purge
set +u; source /home1/crui/anaconda3/etc/profile.d/conda.sh; conda activate scfm_new; set -u
for tag in sweep_k_final sweep_c_final; do
    python "$ROOT/sim/_case/score_case_rerun_preview_extras.py" cs_size "$tag"
done
set +u; conda deactivate; set -u

module purge
module load gcc/13.3.0 r/4.4.2
bash "$ROOT/sim/_style/check_fdr_labels.sh"
SHOW_PREV=0 Rscript "$ROOT/sim/all_shared/sweep_k/compare_methods_sweep_k_final_with_case_preview.R"
SHOW_PREV=0 Rscript "$ROOT/sim/partially_shared/sweep_c/compare_methods_sweep_c_final_with_case_preview.R"

module purge
set +u; conda activate scfm_new; set -u
python "$ROOT/sim/_case/combine_with_case_updated.py" sweep_k_final
python "$ROOT/sim/_case/combine_with_case_updated.py" sweep_c_final
ls -la "$ROOT"/output/sim_all_shared/sim_sweep_k_final_with_case_updated*.png "$ROOT"/output/sim_partially_shared/sim_sweep_c_final_with_case_updated*.png
