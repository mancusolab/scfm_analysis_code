#!/bin/sh
#SBATCH --time=02:00:00
#SBATCH --mem=8Gb
#SBATCH --array=1-200
#SBATCH --partition=main
#SBATCH --account=nmancuso_8
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/all_shared/sweep_rho_g/logs/ctact_sweeprho_g_python_%A_%a.out

# Cell-type-activity (Power-of-causal-cell-type panel) -- Python leg
# (scFM CTI / SuSiE / CAFEH activity) for the all-shared sweep_rho_g supplementary figure.
#
# Reuses the generic driver sim/partially_shared/celltype_membership/
# sim_pheno_celltype_membership.py unchanged (it handles any (k, c); here c = k,
# i.e. fully shared -- every cell type is causal, so FDR-of-CT is undefined and
# only Power-of-causal-cell-type is scored, per MASTER §9.1 decision 2026-06-27).
#
# Grid: sim_params_sweep_rho_g_final.tsv (4 lines, k = c = 9), 200 genes. Clone of
# sweep_k/run_ctact_python_sweep_k.sh. Sweep tag 'ctact_sweeprho_g' + seed mult 23300
# (MASTER section 9.7) keep these files isolated from every other run.

source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm_new
export PYTHONPATH=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_utils:$PYTHONPATH

# Pin math threads to 1 so co-scheduled array tasks don't oversubscribe a node.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
DRIVERDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/partially_shared/celltype_membership

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
params_set_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/sim_params_sweep_rho_g_final.tsv"
total_lines=$(wc -l < "$params_set_file")

IDX=$NR
read ID CHR SYMBOL P0 P1 <<< "$(sed "${IDX}q;d" "$IDX_file")"
echo "${IDX} ${ID}"

cd "$DATADIR/$ID"

for LINE in $(seq 1 "$total_lines"); do
    read _N _L _k _c _rho_g _rho_y _h2g <<< "$(sed "${LINE}q;d" "$params_set_file")"
    seed=$((LINE * 23300 + IDX))

    python "$DRIVERDIR/sim_pheno_celltype_membership.py" \
        "$DATADIR/${ID}/${ID}" \
        "$_N" "$_L" "$_k" "$_c" \
        "$_rho_g" "$_rho_y" "$_h2g" \
        "$seed" "$LINE" "ctact_sweeprho_g"
done
