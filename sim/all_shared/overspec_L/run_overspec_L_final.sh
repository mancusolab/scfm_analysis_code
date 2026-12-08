#!/bin/sh
#SBATCH --time=24:00:00
#SBATCH --mem=6Gb
#SBATCH --array=1-200
#SBATCH --partition=conti

# Stage 1 -- L-overspecification sim (all-shared, L_sim = 2 fixed,
# L_infer in {2, 3, 5, 10}). One gene per array task, looping the 4 arms.
#
# SEED IS LINE-INDEPENDENT ON PURPOSE: seed = 15500 + IDX, so all four arms
# of a gene see byte-identical X/Y and the comparison is paired in L_infer
# alone. 15500 is not a multiple of any registered seed multiplier
# (MASTER.md §9.7), so it cannot collide with LINE*mult+IDX from any sweep.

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
rm -f ${ID}*.overspec_L_final.*.tsv

seed=$((15500 + IDX))

for LINE in $(seq 1 "$total_lines"); do
    read _N _L_sim _L_infer _k _c _rho_g _rho_y _h2g <<< "$(sed "${LINE}q;d" "$params_set_file")"

    echo "Stage 1 overspec_L_final LINE=${LINE} (L_sim=${_L_sim}, L_infer=${_L_infer})..."

    python "$SCRIPTDIR/sim_pheno_overspec_L_final.py" \
        "$DATADIR/${ID}/${ID}" \
        "$_N" "$_L_sim" "$_L_infer" "$_k" "$_c" \
        "$_rho_g" "$_rho_y" "$_h2g" \
        "$seed" "$LINE" "overspec_L_final" \
        --pcf 0.8
done
