#!/bin/sh
#SBATCH --time=02:00:00
#SBATCH --mem=8Gb
#SBATCH --array=1-200
#SBATCH --partition=main
#SBATCH --account=nmancuso_8
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/all_shared/overspec_L/logs/ctact_overspecL_python_%A_%a.out

# Cell-type-activity (cell type power panel) -- Python leg (scFM CTI / SuSiE /
# CAFEH) for the L-overspecification supplementary figure.
#
# One dataset per gene (L_sim = 2), four L_infer arms {2,3,5,10} read from
# sim_params_overspec_L_final.tsv and fit on the same X/Y. Seed is
# LINE-independent, 25300 + IDX (MASTER section 9.7), like the main
# overspec_L run (15500 + IDX) but disjoint from it. Tag 'ctact_overspecL'.

source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm_new
export PYTHONPATH=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_utils:$PYTHONPATH

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
SCRIPTDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/all_shared/overspec_L

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
params_set_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/sim_params_overspec_L_final.tsv"

IDX=$NR
read ID CHR SYMBOL P0 P1 <<< "$(sed "${IDX}q;d" "$IDX_file")"
echo "${IDX} ${ID}"

# Shared design from line 1; L_infer arms = column 3 of every line.
read _N _L_sim _ _k _c _rho_g _rho_y _h2g <<< "$(sed "1q;d" "$params_set_file")"
L_INFER_LIST=$(cut -f3 "$params_set_file" | paste -sd,)
seed=$((25300 + IDX))

cd "$DATADIR/$ID"

python "$SCRIPTDIR/sim_pheno_ctact_overspec_L.py" \
    "$DATADIR/${ID}/${ID}" \
    "$_N" "$_L_sim" "$L_INFER_LIST" "$_k" "$_c" \
    "$_rho_g" "$_rho_y" "$_h2g" \
    "$seed" "ctact_overspecL"
