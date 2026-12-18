#!/bin/bash
#SBATCH --time=0:15:00
#SBATCH --mem=4Gb
#SBATCH --partition=conti
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/08_ct_sharing/logs/stratified.%j.out

# Stage 08b -- effect-sharing correlation stratified by lead-SNP distance to TSS
# (Figure 5 and Supplementary Figure S18).
# Light (3,139 small TSVs + one plot, ~1 min); runnable directly on a login
# node as `bash run_stratified.sh` or via `sbatch -M condo run_stratified.sh`.
#
# Aggregator runs in the scfm_new conda env. --check reproduces Stage 08's
# ct_sharing_matrix.tsv to 1e-12 with the copied helpers before the real run.
# Plot uses R 4.3.1 (Stage 08 doc section 8).
#
# NOTE: never pipe `module load` (module ... | grep) -- the PATH change is
# lost in the subshell and Rscript is "not found".

set -euo pipefail
STAGE=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/08_ct_sharing
mkdir -p "$STAGE/logs"

source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm_new
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

python "$STAGE/scripts/aggregate_ct_sharing_stratified.py" --check

# All CS-pass effects, strata at 10 kb / 50 kb.
python "$STAGE/scripts/aggregate_ct_sharing_stratified.py" --close-max 10000 --medium-max 50000 \
    --out "$STAGE/output/stratified_10k50k"

conda deactivate
module purge
module load legacy/CentOS7 gcc/11.3.0 openblas/0.3.20 r/4.3.1
# < 10 kb matrix + differences from it; writes ct_sharing_tss_delta_long.tsv, the
# source of the supplementary table of sharing correlations by distance stratum.
Rscript "$STAGE/scripts/plot_ct_sharing_tss_delta.R" "$STAGE/output/stratified_10k50k"
# All effects | (< 10 kb) - all effects | (> 50 kb) - all effects, short cell type codes.
# Supplementary Figure S18: nine cell types.
Rscript "$STAGE/scripts/plot_ct_sharing_tss_delta.R" "$STAGE/output/stratified_10k50k" --vs-all --short-labels
# Figure 5: pairs with < 200 genes in any panel removed -> plasma cells dropped, 8 x 8.
Rscript "$STAGE/scripts/plot_ct_sharing_tss_delta.R" "$STAGE/output/stratified_10k50k" --vs-all --min-pair-genes=200 --short-labels
