#!/bin/sh
# cts_strength_1s_final: "mixed effects 3" redesigned as 1 shared + 3 CTS effects.
# Grid
# sim_params_cts_strength_1s_final.tsv (n_shared = 1), seed multiplier 19000.
# The 2-shared run (tag cts_strength_final, mult 3000) is left untouched.
#SBATCH --time=12:00:00
#SBATCH --mem=6Gb
#SBATCH --array=1-200
#SBATCH --partition=main
#SBATCH --account=nmancuso_8

source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm_new
export PYTHONPATH=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_utils:$PYTHONPATH

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
SCRIPTDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/partially_shared/cts_strength

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
params_set_file="/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/partially_shared/cts_strength/sim_params_cts_strength_1s_final.tsv"
total_lines=$(wc -l < "$params_set_file")

IDX=$NR
read ID CHR SYMBOL P0 P1 <<< "$(sed "${IDX}q;d" "$IDX_file")"
echo "${IDX} ${ID}"

cd "$DATADIR/$ID"
rm -f ${ID}*.cts_strength_1s_final.*.tsv

for LINE in $(seq 1 "$total_lines"); do
    read _N _n_shared _n_cts _k _rho_g _rho_y _h2g _cts_scale <<< "$(sed "${LINE}q;d" "$params_set_file")"
    seed=$((LINE * 19000 + IDX))

    python "$SCRIPTDIR/sim_pheno_cts_strength_final.py" \
        "$DATADIR/${ID}/${ID}" \
        "$_N" "$_n_shared" "$_n_cts" "$_k" \
        "$_rho_g" "$_rho_y" "$_h2g" "$_cts_scale" \
        "$seed" "$LINE" "cts_strength_1s_final" \
        --pcf 0.8
done
