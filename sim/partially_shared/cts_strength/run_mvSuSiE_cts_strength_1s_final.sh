#!/bin/sh
# cts_strength_1s_final: "mixed effects 3" redesigned as 1 shared + 3 CTS effects.
# Grid
# sim_params_cts_strength_1s_final.tsv (n_shared = 1), seed multiplier 19000.
# The 2-shared run (tag cts_strength_final, mult 3000) is left untouched.
#SBATCH --time=12:00:00
#SBATCH --mem=10Gb
#SBATCH --array=1-20
#SBATCH --partition=main
#SBATCH --account=nmancuso_8

source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm
module purge
module load gcc/13.3.0
module load r/4.4.2

if [ ! $SLURM_ARRAY_TASK_ID ]; then
  NR=$1
else
  NR=$SLURM_ARRAY_TASK_ID
fi

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
SCRIPTDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/partially_shared/cts_strength

start=`python -c "print( 1 + 10 *int(int($NR-1)))"`
stop=$((start + 9))

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
params_set_file="/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/partially_shared/cts_strength/sim_params_cts_strength_1s_final.tsv"
total_lines=$(wc -l < "$params_set_file")

for IDX in $(seq $start $stop); do
  params=$(sed "${IDX}q;d" "$IDX_file")
  echo "${IDX} ${params}"
  read ID CHR SYMBOL P0 P1 <<< "$params"
  cd "$DATADIR/$ID"

  for LINE in $(seq 1 $total_lines); do
      read _N _n_shared _n_cts _k _rho_g _rho_y _h2g _cts_scale <<< "$(sed "${LINE}q;d" "$params_set_file")"

      h2g_string=$(echo $_h2g | tr -d '[] ' | tr ',' '_')
      seed=$((LINE * 19000 + IDX))

      echo "Running mvSuSiE for cts_strength_1s_final LINE=${LINE} (cts_scale=${_cts_scale})..."

      Rscript "$SCRIPTDIR/run_mvSuSiE_on_sim_cts_strength_final.r" \
          "${ID}" "$_N" "$_n_shared" "$_n_cts" "$_k" \
          "$_rho_g" "$_rho_y" "$h2g_string" "$_cts_scale" \
          "$seed" "$LINE" "cts_strength_1s_final"
  done
done
