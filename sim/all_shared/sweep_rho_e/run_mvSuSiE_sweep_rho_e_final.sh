#!/bin/sh
#SBATCH --time=12:00:00
#SBATCH --mem=10Gb
#SBATCH --array=1-20
#SBATCH --partition=conti


source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm
module purge
module load gcc/13.3.0
module load r/4.4.2

if [ ! $SLURM_ARRAY_TASK_ID ]; then
  NR=$1
  SCRATCHDIR=`echo $PWD`
else
  NR=$SLURM_ARRAY_TASK_ID
fi

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
SCRIPTDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/all_shared/sweep_rho_e
SHAREDDIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim

start=`python -c "print( 1 + 10 *int(int($NR-1)))"`
stop=$((start + 9))

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
params_set_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/sim_params_sweep_rho_e_final.tsv"
total_lines=$(wc -l < "$params_set_file")

for IDX in $(seq $start $stop); do
  params=$(sed "${IDX}q;d" "$IDX_file")

  echo "${IDX} ${params}"

  read ID CHR SYMBOL P0 P1 <<< "$params"

  cd $DATADIR/$ID

  for LINE in $(seq 1 $total_lines); do
      all_params_set=$(sed "${LINE}q;d" "$params_set_file")
      read _N _L _k _c _rho_g _rho_y _h2g <<< "$all_params_set"

      h2g_string=$(echo $_h2g | tr -d '[] ' | tr ',' '_')
      seed=$((LINE * 6000 + IDX))

      echo "Running mvSuSiE for sweep_rho_e_final LINE=${LINE} (N=${_N})..."

      Rscript "$SHAREDDIR/run_mvSuSiE_on_sim_sweep_shared.r" \
          "${ID}" "$_N" "$_L" "$_k" "$_c" \
          "$_rho_g" "$_rho_y" "$h2g_string" "$seed" "$LINE" "sweep_rho_e_final"

  done
done
