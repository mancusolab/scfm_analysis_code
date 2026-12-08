#!/bin/sh
# cts_strength_1s_final: "mixed effects 3" redesigned as 1 shared + 3 CTS effects.
# Grid
# sim_params_cts_strength_1s_final.tsv (n_shared = 1), seed multiplier 19000.
# The 2-shared run (tag cts_strength_final, mult 3000) is left untouched.
#SBATCH --time=24:00:00
#SBATCH --mem=10Gb
#SBATCH --array=1-200
#SBATCH --partition=main
#SBATCH --account=nmancuso_8

# CASE runner for partially_shared/cts_strength (scenario_kind=cts). Builds the
# ID_N_nshared_ncts_k_..._cts_scale_seed prefix and emits causal_type-stratified
# coverage. Seed mult 19000 (MASTER 9.7) MUST match run_cts_strength_1s_final.sh. One gene per
# task, all param lines (cts_scale in {0.5, 1.0, 2.0}).

module purge
module load gcc/13.3.0
module load r/4.4.2

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
CASEDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_case

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
params_set_file="/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/partially_shared/cts_strength/sim_params_cts_strength_1s_final.tsv"
total_lines=$(wc -l < "$params_set_file")

IDX=$NR
read ID CHR SYMBOL P0 P1 <<< "$(sed "${IDX}q;d" "$IDX_file")"
echo "${IDX} ${ID}"

cd "$DATADIR/$ID"

for LINE in $(seq 1 "$total_lines"); do
    read _N _n_shared _n_cts _k _rho_g _rho_y _h2g _cts_scale <<< "$(sed "${LINE}q;d" "$params_set_file")"

    h2g_string=$(echo $_h2g | tr -d '[] ' | tr ',' '_')
    seed=$((LINE * 19000 + IDX))

    echo "Running CASE for cts_strength_1s_final LINE=${LINE} (cts_scale=${_cts_scale})..."

    Rscript "$CASEDIR/run_CASE_on_sim_mixed_effects.r" \
        cts "${ID}" "$_N" "$_n_shared" "$_n_cts" "$_k" \
        "$_rho_g" "$_rho_y" "$h2g_string" "$_cts_scale" "$seed" "$LINE" "cts_strength_1s_final"
done
