#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --time=6:00:00
#SBATCH --mem=10Gb
#SBATCH --cpus-per-task=1
#SBATCH --array=1-200
#SBATCH --partition=main
#SBATCH --output=/scratch1/%u/case_diagnostic_logs/cs_signal-%x-%A_%a.out

# Credible-set FDR per SIGNAL for the supplementary all-shared sweeps
# (docs/sim_case_rerun.md Phase D, 2026-10-25). Same route as Figure 2
# (run_cs_size_preview.sh, 2026-09-30) on the five sweeps S3-S7. One gene per
# array task, looping the parameter lines of the sweep selected by TAG
# (--export=ALL,TAG=sweep_h2g_final). Per line:
#   1. rebuild CASE's per-cell-type credible sets from the in-place
#      <prefix>.case.pip_mat.tsv -- the LOCKED run (null-SNP V, 2026-09-28/30);
#      there is no "previous" leg, that pip_mat was overwritten by the rerun;
#   2. re-fit SuSiE per cell type and score union-per-signal size + has_causal
#      for SuSiE and CASE (score_cs_size_per_signal.py).
# Every output goes to OUTDIR on scratch; nothing in the sim data directory is
# written or removed. The merged table (score_case_rerun_preview_extras.py
# cs_size <TAG>) under output/sim_all_shared/ is the durable copy.
#
#   sbatch -M discovery --job-name=cs_h2g --export=ALL,TAG=sweep_h2g_final run_cs_signal_fdr_supp.sh

set -euo pipefail
NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
CASEDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_case
IDXDIR=/project2/nmancuso_8/users/crui/scfm_analysis/idx_file
OUTDIR=/scratch1/$USER/case_rerun_preview/${TAG}_cs_size
export TMPDIR=/scratch1/$USER/tmp; mkdir -p "$TMPDIR"

# Seed multipliers from each sweep's run_sweep_<x>_final.sh (MASTER section 9.7).
case "$TAG" in
    sweep_N_final)     MULT=3000 ;;
    sweep_L_final)     MULT=9000 ;;
    sweep_h2g_final)   MULT=8000 ;;
    sweep_rho_e_final) MULT=6000 ;;
    sweep_rho_g_final) MULT=5000 ;;
    *) echo "unknown TAG: $TAG (expected one of the five supplementary all-shared sweeps)"; exit 1 ;;
esac
params_set_file="$IDXDIR/sim_params_${TAG}.tsv"
total_lines=$(wc -l < "$params_set_file")

IDX=$NR
read ID CHR SYMBOL P0 P1 <<< "$(sed "${IDX}q;d" "$IDXDIR/200_genes_sampled.tsv")"
echo "${IDX} ${ID} TAG=${TAG} lines=${total_lines} MULT=${MULT}"

mkdir -p "$OUTDIR"
cd "$DATADIR/$ID"

prefix_for_line () {
    local LINE=$1
    read _N _L _k _c _rho_g _rho_y _h2g <<< "$(sed "${LINE}q;d" "$params_set_file")"
    h2g_string=$(echo $_h2g | tr -d '[] ' | tr ',' '_')
    seed=$((LINE * MULT + IDX))
    prefix="${ID}_${_N}_${_L}_${_k}_${_c}_${_rho_g}_${_rho_y}_${h2g_string}_${seed}.${TAG}"
}

# --- step 1: CASE credible sets from the locked in-place posterior (R) ---
module purge
module load gcc/13.3.0
module load r/4.4.2
for LINE in $(seq 1 "$total_lines"); do
    prefix_for_line "$LINE"
    test -s "${prefix}.case.pip_mat.tsv" || { echo "missing ${prefix}.case.pip_mat.tsv"; exit 2; }
    Rscript "$CASEDIR/dump_case_cs_from_pip_mat.r" "$prefix" \
        "${prefix}.case.pip_mat.tsv" "$OUTDIR/${prefix}.case.cs.tsv"
done

# --- step 2: SuSiE fits + per-signal scoring (Python) ---
module purge
set +u; source /home1/crui/anaconda3/etc/profile.d/conda.sh; conda activate scfm_new; set -u
export PYTHONPATH=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_utils:${PYTHONPATH:-}
for LINE in $(seq 1 "$total_lines"); do
    prefix_for_line "$LINE"
    python "$CASEDIR/score_cs_size_per_signal.py" "$prefix" "$_L" "$OUTDIR" \
        --case-cs case "$OUTDIR/${prefix}.case.cs.tsv"
done
echo "DONE ${IDX} ${ID} ${TAG}"
