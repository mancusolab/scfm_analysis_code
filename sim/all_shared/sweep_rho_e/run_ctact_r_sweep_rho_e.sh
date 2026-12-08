#!/bin/sh
#SBATCH --time=02:00:00
#SBATCH --mem=10Gb
#SBATCH --array=1-200
#SBATCH --partition=main
#SBATCH --account=nmancuso_8
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/all_shared/sweep_rho_e/logs/ctact_sweeprho_e_r_%A_%a.out

# Cell-type-activity (Power panel) -- R leg (mvSuSiE LFSR / CASE per-CT-CS
# activity) for the all-shared sweep_rho_e supplementary figure. Reads the X/Y persisted by
# run_ctact_python_sweep_rho_e.sh (sweep_tag 'ctact_sweeprho_e'); MUST run after the
# Python leg (submit with --dependency=afterok). Same grid / seed mult 24300.

module purge
module load gcc/13.3.0
module load r/4.4.2

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
CASEDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_case

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
params_set_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/sim_params_sweep_rho_e_final.tsv"
total_lines=$(wc -l < "$params_set_file")

IDX=$NR
read ID CHR SYMBOL P0 P1 <<< "$(sed "${IDX}q;d" "$IDX_file")"
echo "${IDX} ${ID}"

cd "$DATADIR/$ID"

for LINE in $(seq 1 "$total_lines"); do
    read _N _L _k _c _rho_g _rho_y _h2g <<< "$(sed "${LINE}q;d" "$params_set_file")"
    seed=$((LINE * 24300 + IDX))

    Rscript "$CASEDIR/run_ctact_mvsusie_case.r" \
        "$DATADIR/${ID}/${ID}" \
        "$_N" "$_L" "$_k" "$_c" \
        "$_rho_g" "$_rho_y" "$_h2g" \
        "$seed" "$LINE" "ctact_sweeprho_e"
done
