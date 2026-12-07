#!/bin/sh
#SBATCH --time=24:00:00
#SBATCH --mem=10Gb
#SBATCH --array=1-200
#SBATCH --partition=conti

# CASE runner for partially_shared/sweep_c (c-of-k partial sharing). Same prefix
# layout as the all-shared sweeps (ID_N_L_k_c_...), no causal_type column, so it
# reuses the all-shared runner run_CASE_on_sim_sweep_shared.r UNCHANGED. One gene
# per array task (CASE is the slow MCEM method), looping all param lines.

module purge
module load gcc/13.3.0
module load r/4.4.2

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
CASEDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_case

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
params_set_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/sim_params_sweep_c_final.tsv"
total_lines=$(wc -l < "$params_set_file")

IDX=$NR
read ID CHR SYMBOL P0 P1 <<< "$(sed "${IDX}q;d" "$IDX_file")"
echo "${IDX} ${ID}"

cd "$DATADIR/$ID"

for LINE in $(seq 1 "$total_lines"); do
    read _N _L _k _c _rho_g _rho_y _h2g <<< "$(sed "${LINE}q;d" "$params_set_file")"

    h2g_string=$(echo $_h2g | tr -d '[] ' | tr ',' '_')
    seed=$((LINE * 4000 + IDX))

    echo "Running CASE for sweep_c_final LINE=${LINE} (c=${_c})..."

    Rscript "$CASEDIR/run_CASE_on_sim_sweep_shared.r" \
        "${ID}" "$_N" "$_L" "$_k" "$_c" \
        "$_rho_g" "$_rho_y" "$h2g_string" "$seed" "$LINE" "sweep_c_final"
done
