#!/bin/bash
#SBATCH --job-name=supp_signal_fdr
#SBATCH --account=nmancuso_8
#SBATCH --partition=main
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=/scratch1/%u/case_diagnostic_logs/supp_signal_fdr-%j.out
#
# Supplementary all-shared sweeps S3-S7 (sweep_N / L / h2g / rho_e / rho_g):
# merge the per-signal credible-set tables produced by run_cs_signal_fdr_supp.sh
# and re-render the five with-CASE figures with SuSiE / CASE credible-set FDR
# per SIGNAL (docs/sim_case_rerun.md Phase D, 2026-10-25). Plot-only otherwise:
# PIP / CS size / Coverage read the same locked tables as the 2026-10-19 render.
# Staged under output/sim_all_shared/, nothing promoted. Discovery `main`
# because the per-sweep run_plot_* runners are `conti` (Endeavour-only).
#
#   sbatch -M discovery sim/_case/render_supp_sweeps_signal_fdr.sh
# Optional: TAGS="sweep_h2g_final" to restrict.
set -euo pipefail
ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2
export TMPDIR=/scratch1/$USER/tmp; mkdir -p "$TMPDIR"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
TAGS=${TAGS:-"sweep_N_final sweep_L_final sweep_h2g_final sweep_rho_e_final sweep_rho_g_final"}

# --- 1. merge per-gene per-signal tables -> output/sim_all_shared/<tag>_allgenes_sim_results_cs_size_signal.tsv
module purge
set +u; source /home1/crui/anaconda3/etc/profile.d/conda.sh; conda activate scfm_new; set -u
for tag in $TAGS; do
    echo "=== $(date '+%F %T') merge $tag"
    python "$ROOT/sim/_case/score_case_rerun_preview_extras.py" cs_size "$tag"
done

# --- 2. render (section 9.2.1 label guard first: figures say FDR, never FDP)
module purge
module load gcc/13.3.0 r/4.4.2
bash "$ROOT/sim/_style/check_fdr_labels.sh"
for tag in $TAGS; do
    x=${tag#sweep_}; x=${x%_final}
    echo "=== $(date '+%F %T') Rscript sim/all_shared/sweep_$x/compare_methods_${tag}_with_case.R"
    Rscript "$ROOT/sim/all_shared/sweep_$x/compare_methods_${tag}_with_case.R"
done
echo "=== $(date '+%F %T') DONE"
