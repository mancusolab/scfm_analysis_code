#!/bin/sh
#SBATCH --time=12:00:00
#SBATCH --mem=6Gb
#SBATCH --array=1-200
#SBATCH --partition=conti
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=crui@usc.edu

source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm_new
export PYTHONPATH=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_utils:$PYTHONPATH

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
SCRIPTDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/partially_shared/sweep_c
SHAREDDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
params_set_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/sim_params_sweep_c_final.tsv"
total_lines=$(wc -l < "$params_set_file")

IDX=$NR
read ID CHR SYMBOL P0 P1 <<< "$(sed "${IDX}q;d" "$IDX_file")"
echo "${IDX} ${ID}"

cd "$DATADIR/$ID"
rm -f ${ID}*.sweep_c_final.*.tsv

for LINE in $(seq 1 "$total_lines"); do
    read _N _L _k _c _rho_g _rho_y _h2g <<< "$(sed "${LINE}q;d" "$params_set_file")"
    seed=$((LINE * 4000 + IDX))

    python "$SHAREDDIR/sim_pheno_sweep_shared.py" \
        "$DATADIR/${ID}/${ID}" \
        "$_N" "$_L" "$_k" "$_c" \
        "$_rho_g" "$_rho_y" "$_h2g" \
        "$seed" "$LINE" "sweep_c_final" \
        --pcf 0.8
done
