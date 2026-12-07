#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=debug
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --job-name=finngen_rep
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/experiments/finngen_replication/logs/replication.%j.out

# FinnGen replication (experiments/finngen_replication/plan.md): credible set
# replication per OneK1K cell type for SuSiE, mvSuSiE and scFM, then the bar
# plots.
# Output: experiments/finngen_replication/output/replication/
#
# Run:        sbatch submit_replication.sh
# One method: sbatch --export=ALL,METHODS=SuSiE submit_replication.sh

set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
V2=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data
ROOT=$V2/experiments/finngen_replication

module purge
source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm_new
for METHOD in ${METHODS:-SuSiE mvSuSiE scFM}; do
  python $ROOT/scripts/replication_per_celltype.py \
    --method $METHOD \
    --harmonised-dir $ROOT/output/harmonised \
    --geno-dir $V2/00_preprocessing/output/inputs_corrected \
    --scfm-dir $V2/01_run_methods/output/scfm \
    --mvsusie-dir $V2/01_run_methods/output/mvsusie \
    --finngen-cis-dir $ROOT/data/finngen_l1_cis \
    --out-dir $ROOT/output/replication \
    --threads $SLURM_CPUS_PER_TASK
done
conda deactivate

module purge
module load gcc/13.3.0 r/4.4.2
for TAG in susie mvsusie scfm; do
  Rscript $ROOT/scripts/plot_replication_per_celltype.R $TAG
done
Rscript $ROOT/scripts/plot_replication_per_celltype_methods.R
Rscript $ROOT/scripts/plot_replication_counts_per_celltype_methods.R
