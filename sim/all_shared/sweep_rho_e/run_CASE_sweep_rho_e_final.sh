#!/bin/sh
#SBATCH --time=24:00:00
#SBATCH --mem=10Gb
#SBATCH --array=1-200
#SBATCH --partition=conti

# CASE runner for sweep_rho_e_final (all-shared). One gene per array task, looping over the
# sweep_rho_e_final parameter lines. Reads the X/Y matrices persisted by Stage 1, converts
# to summary statistics, runs CASE, and writes per-gene case.* metric files.
# Templated on run_CASE_sweep_k_final.sh; seed multiplier (6000) matches
# run_sweep_rho_e_final.sh so reconstructed X/Y filenames resolve.

module purge
module load gcc/13.3.0
module load r/4.4.2

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
CASEDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_case

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
params_set_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/sim_params_sweep_rho_e_final.tsv"
total_lines=$(wc -l < "$params_set_file")

IDX=$NR
params=$(sed "${IDX}q;d" "$IDX_file")
echo "${IDX} ${params}"
read ID CHR SYMBOL P0 P1 <<< "$params"

cd $DATADIR/$ID

# Idempotent: clear any prior CASE metric files for this tag before rerunning.
rm -f ${ID}*.sweep_rho_e_final.case.*.tsv

for LINE in $(seq 1 $total_lines); do
    all_params_set=$(sed "${LINE}q;d" "$params_set_file")
    read _N _L _k _c _rho_g _rho_y _h2g <<< "$all_params_set"

    h2g_string=$(echo $_h2g | tr -d '[] ' | tr ',' '_')
    seed=$((LINE * 6000 + IDX))

    echo "Running CASE for sweep_rho_e_final LINE=${LINE} (k=${_k})..."

    Rscript "$CASEDIR/run_CASE_on_sim_sweep_shared.r" \
        "${ID}" "$_N" "$_L" "$_k" "$_c" \
        "$_rho_g" "$_rho_y" "$h2g_string" "$seed" "$LINE" "sweep_rho_e_final"
done
