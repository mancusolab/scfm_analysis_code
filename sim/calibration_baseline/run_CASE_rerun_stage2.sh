#!/bin/sh
#SBATCH --account=nmancuso_8
#SBATCH --time=2:00:00
#SBATCH --mem=10Gb
#SBATCH --cpus-per-task=1
#SBATCH --array=1-200
#SBATCH --partition=main
#SBATCH --output=/scratch1/%u/case_diagnostic_logs/stage2-%A_%a.out

# CASE rerun stage 2 (docs/sim_case_rerun.md) -- CASE on all 200 calibration-
# baseline genes with V from the paper's null-SNP estimator (null_moment),
# default screen, seeded. One gene per array task, read from
# case_rerun_stage2_tasks.tsv:
#   task  gene_idx  ID  M  v_mode  sig_thres  rep
# Reads the X/Y matrices persisted by Stage 1. Writes only to OUTDIR; the
# production `.case.pip_all.tsv` files are untouched.
#
# The log directory must exist before submission:
#   mkdir -p /scratch1/$USER/case_diagnostic_logs

module purge
module load gcc/13.3.0
module load r/4.4.2

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
SCRIPTDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/calibration_baseline
OUTDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/results/sim_calibration_baseline/case_diagnostics/stage2_per_task

task_file="$SCRIPTDIR/case_rerun_stage2_tasks.tsv"
params_set_file="$SCRIPTDIR/params_calibration_baseline.tsv"

read TASK IDX ID M V_MODE SIG_THRES REP <<< "$(sed "${NR}q;d" "$task_file")"
echo "${TASK} ${IDX} ${ID} M=${M} ${V_MODE} ${SIG_THRES} rep=${REP}"

mkdir -p "$OUTDIR"
cd "$DATADIR/$ID"

LINE=1
read _N _L _k _c _rho_g _rho_y _h2g <<< "$(sed "${LINE}q;d" "$params_set_file")"

h2g_string=$(echo $_h2g | tr -d '[] ' | tr ',' '_')
seed=$((LINE * 13000 + IDX))

Rscript "$SCRIPTDIR/run_CASE_calibration_diagnostic.r" \
    "${ID}" "$_N" "$_L" "$_k" "$_c" \
    "$_rho_g" "$_rho_y" "$h2g_string" "$seed" "$LINE" "calibration_baseline" \
    "$IDX" "$V_MODE" "$SIG_THRES" "$REP" "$OUTDIR"
