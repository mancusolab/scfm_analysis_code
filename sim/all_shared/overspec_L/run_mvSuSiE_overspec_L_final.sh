#!/bin/sh
#SBATCH --time=24:00:00
#SBATCH --mem=10Gb
#SBATCH --array=1-20
#SBATCH --partition=conti

# Stage 2 -- mvSuSiE for overspec_L_final. 10 genes per array task,
# looping the 4 L_infer arms. Seed must match run_overspec_L_final.sh
# (15500 + IDX, LINE-independent) so the X/Y filenames resolve.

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
SCRIPTDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/all_shared/overspec_L

start=`python -c "print( 1 + 10 *int(int($NR-1)))"`
stop=$((start + 9))

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
params_set_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/sim_params_overspec_L_final.tsv"
total_lines=$(wc -l < "$params_set_file")

for IDX in $(seq $start $stop); do
  params=$(sed "${IDX}q;d" "$IDX_file")

  echo "${IDX} ${params}"

  read ID CHR SYMBOL P0 P1 <<< "$params"

  cd $DATADIR/$ID

  seed=$((15500 + IDX))

  for LINE in $(seq 1 $total_lines); do
      all_params_set=$(sed "${LINE}q;d" "$params_set_file")
      read _N _L_sim _L_infer _k _c _rho_g _rho_y _h2g <<< "$all_params_set"

      h2g_string=$(echo $_h2g | tr -d '[] ' | tr ',' '_')

      echo "Running mvSuSiE for overspec_L_final LINE=${LINE} (L_infer=${_L_infer})..."

      Rscript "$SCRIPTDIR/run_mvSuSiE_on_sim_overspec_L.r" \
          "${ID}" "$_N" "$_L_sim" "$_L_infer" "$_k" "$_c" \
          "$_rho_g" "$_rho_y" "$h2g_string" "$seed" "$LINE" "overspec_L_final"

  done
done
