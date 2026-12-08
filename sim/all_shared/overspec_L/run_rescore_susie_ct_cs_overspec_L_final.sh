#!/bin/sh
#SBATCH --time=4:00:00
#SBATCH --mem=6Gb
#SBATCH --array=1-200
#SBATCH --partition=conti

# Stage 2c (SuSiE) -- per-cell-type CS counts for overspec_L_final. One gene
# per array task, looping the 4 L_infer arms. Regenerates X/Y from the same
# seed as Stage 1 (15500 + IDX) so the per-CT SuSiE refits are exact.

source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm_new
export PYTHONPATH=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_utils:$PYTHONPATH

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
SCRIPTDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/all_shared/overspec_L

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
params_set_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/sim_params_overspec_L_final.tsv"
total_lines=$(wc -l < "$params_set_file")

IDX=$NR
read ID CHR SYMBOL P0 P1 <<< "$(sed "${IDX}q;d" "$IDX_file")"
echo "${IDX} ${ID}"

cd "$DATADIR/$ID"
rm -f ${ID}*.overspec_L_final.ct_cs.tsv

seed=$((15500 + IDX))

for LINE in $(seq 1 "$total_lines"); do
    read _N _L_sim _L_infer _k _c _rho_g _rho_y _h2g <<< "$(sed "${LINE}q;d" "$params_set_file")"
    echo "Stage 2c overspec_L_final LINE=${LINE} (L_infer=${_L_infer})..."
    python "$SCRIPTDIR/rescore_susie_ct_cs_overspec_L.py" \
        "$DATADIR/${ID}/${ID}" \
        "$_N" "$_L_sim" "$_L_infer" "$_k" "$_c" \
        "$_rho_g" "$_rho_y" "$_h2g" \
        "$seed" "$LINE" "overspec_L_final"
done
