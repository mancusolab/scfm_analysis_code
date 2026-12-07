#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --time=6:00:00
#SBATCH --mem=10Gb
#SBATCH --cpus-per-task=1
#SBATCH --array=1-200
#SBATCH --partition=main
#SBATCH --output=/scratch1/%u/case_diagnostic_logs/preview-%x-%A_%a.out
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=crui@usc.edu

# Credible-set size per signal, PREVIEW (docs/sim_case_rerun.md). One gene per
# array task, looping the parameter lines of the sweep selected by TAG
# (sweep_k_final | sweep_c_final, passed with --export). Per line:
#   1. rebuild CASE's per-cell-type credible sets from the saved PIP matrices,
#      updated run (scratch) and previous run (sim data directory, read only);
#   2. re-fit SuSiE per cell type and score union-per-signal sizes for SuSiE
#      and both CASE runs.
# Every output goes to OUTDIR on scratch; nothing in the sim data directory is
# written or removed.
#
#   sbatch -M discovery --job-name=cs_k --export=ALL,TAG=sweep_k_final run_cs_size_preview.sh

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
CASEDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_case
IDXDIR=/project2/nmancuso_8/users/crui/scfm_analysis/idx_file
PREVDIR=/scratch1/$USER/case_rerun_preview/$TAG
OUTDIR=/scratch1/$USER/case_rerun_preview/${TAG}_cs_size

case "$TAG" in
    sweep_k_final) params_set_file="$IDXDIR/sim_params_sweep_k_final.tsv"; MULT=7000 ;;
    sweep_c_final) params_set_file="$IDXDIR/sim_params_sweep_c_final.tsv"; MULT=4000 ;;
    *) echo "unknown TAG: $TAG"; exit 1 ;;
esac
total_lines=$(wc -l < "$params_set_file")

IDX=$NR
read ID CHR SYMBOL P0 P1 <<< "$(sed "${IDX}q;d" "$IDXDIR/200_genes_sampled.tsv")"
echo "${IDX} ${ID} TAG=${TAG}"

mkdir -p "$OUTDIR"
cd "$DATADIR/$ID"

# --- step 1: CASE credible sets (R) ---
module purge
module load gcc/13.3.0
module load r/4.4.2
for LINE in $(seq 1 "$total_lines"); do
    read _N _L _k _c _rho_g _rho_y _h2g <<< "$(sed "${LINE}q;d" "$params_set_file")"
    h2g_string=$(echo $_h2g | tr -d '[] ' | tr ',' '_')
    seed=$((LINE * MULT + IDX))
    prefix="${ID}_${_N}_${_L}_${_k}_${_c}_${_rho_g}_${_rho_y}_${h2g_string}_${seed}.${TAG}"
    Rscript "$CASEDIR/dump_case_cs_from_pip_mat.r" "$prefix" \
        "$PREVDIR/${prefix}.case_nullV.pip_mat.tsv" "$OUTDIR/${prefix}.case_nullV.cs.tsv"
    Rscript "$CASEDIR/dump_case_cs_from_pip_mat.r" "$prefix" \
        "${prefix}.case.pip_mat.tsv" "$OUTDIR/${prefix}.case_prev.cs.tsv"
done

# --- step 2: SuSiE fits + scoring (Python) ---
module purge
source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm_new
export PYTHONPATH=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_utils:$PYTHONPATH
for LINE in $(seq 1 "$total_lines"); do
    read _N _L _k _c _rho_g _rho_y _h2g <<< "$(sed "${LINE}q;d" "$params_set_file")"
    h2g_string=$(echo $_h2g | tr -d '[] ' | tr ',' '_')
    seed=$((LINE * MULT + IDX))
    prefix="${ID}_${_N}_${_L}_${_k}_${_c}_${_rho_g}_${_rho_y}_${h2g_string}_${seed}.${TAG}"
    python "$CASEDIR/score_cs_size_per_signal.py" "$prefix" "$_L" "$OUTDIR" \
        --case-cs case "$OUTDIR/${prefix}.case_nullV.cs.tsv" \
        --case-cs case_prev "$OUTDIR/${prefix}.case_prev.cs.tsv"
done
