#!/bin/sh
#SBATCH --time=02:00:00
#SBATCH --mem=10Gb
#SBATCH --array=1-200
#SBATCH --partition=main
#SBATCH --account=nmancuso_8
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/all_shared/overspec_L/logs/ctact_overspecL_r_%A_%a.out

# Cell-type-activity (cell type power panel) -- R leg (mvSuSiE per L_infer arm
# + CASE fit once) for the L-overspecification supplementary figure. Reads the
# X/Y persisted by run_ctact_python_overspec_L.sh (tag 'ctact_overspecL');
# MUST run after the Python leg (submit with --dependency=afterok). Same seed
# 25300 + IDX.

module purge
module load gcc/13.3.0
module load r/4.4.2

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
SCRIPTDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/all_shared/overspec_L

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
params_set_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/sim_params_overspec_L_final.tsv"

IDX=$NR
read ID CHR SYMBOL P0 P1 <<< "$(sed "${IDX}q;d" "$IDX_file")"
echo "${IDX} ${ID}"

read _N _L_sim _ _k _c _rho_g _rho_y _h2g <<< "$(sed "1q;d" "$params_set_file")"
L_INFER_LIST=$(cut -f3 "$params_set_file" | paste -sd,)
seed=$((25300 + IDX))

cd "$DATADIR/$ID"

Rscript "$SCRIPTDIR/run_ctact_mvsusie_case_overspec_L.r" \
    "$DATADIR/${ID}/${ID}" \
    "$_N" "$_L_sim" "$L_INFER_LIST" "$_k" "$_c" \
    "$_rho_g" "$_rho_y" "$_h2g" \
    "$seed" "ctact_overspecL"
