#!/bin/sh
#SBATCH --time=2:00:00
#SBATCH --mem=6Gb
#SBATCH --partition=conti

source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm_new

SCRIPTDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/calibration_baseline
DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
RESULTS_DIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/results/sim_calibration_baseline

mkdir -p "$RESULTS_DIR"

python "$SCRIPTDIR/aggregate_per_snp_pip.py" \
    --gene-tsv /project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv \
    --data-root "$DATADIR" \
    --sweep-tag calibration_baseline \
    --out "$RESULTS_DIR/per_snp_pip_long.tsv"
