#!/bin/sh
#SBATCH --time=12:00:00
#SBATCH --mem=8Gb
#SBATCH --array=1-200
#SBATCH --partition=conti


source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm_new
export PYTHONPATH=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_utils:$PYTHONPATH

if [ ! $SLURM_ARRAY_TASK_ID ]; then
  NR=$1
  SCRATCHDIR=`echo $PWD`
else
  NR=$SLURM_ARRAY_TASK_ID
fi

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
SCRIPTDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/mixed_effects/sweep_c_final
SHAREDDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/mixed_effects/base

start=$((1 + (NR - 1)))
stop=$start

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
params_set_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/sim_params_me_sweep_c_final.tsv"
total_lines=$(wc -l < "$params_set_file")


for IDX in $(seq $start $stop); do
  params=$(sed "${IDX}q;d" "$IDX_file")

  echo "${IDX} ${params}"

  read ID CHR SYMBOL P0 P1 <<< "$params"

  cd $DATADIR/$ID

    # Clean up any stale mixed_effects outputs for this gene
    rm -f ${ID}*.me_sweep_c_final.*.tsv

    for LINE in $(seq 1 $total_lines); do
        all_params_set=$(sed "${LINE}q;d" "$params_set_file")
        read _N _n_shared _n_cts _k _rho_g _rho_y _h2g <<< "$all_params_set"

        seed=$((LINE * 11000 + IDX))

        python "$SHAREDDIR/sim_pheno_mixed_effects.py" \
            "$DATADIR/${ID}/${ID}" \
            "$_N" "$_n_shared" "$_n_cts" "$_k" \
            "$_rho_g" "$_rho_y" "$_h2g" \
            "$seed" "$LINE" "me_sweep_c_final"

    done
done
