#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=main
#SBATCH --time=1:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --array=1-965%100
#SBATCH --job-name=scfm_unified
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/logs/scfm_unified.%A_%a.out

# scFM on all OneK1K genes, ONE fit per gene writing credible sets, per-SNP PIP
# and cell-type loadings / active cell types together (user decision
# 2026-11-09, docs/real_data_stage01_unified_rerun.md). Same fit call as the
# 2026-09-21 run (no pcf, check_null_threshold = 0, no shrinkage).
# Output: 01_run_methods/output/scfm_unified/  (new directory; nothing existing
# is overwritten). 10 genes per task, skip-if-exists.
# Resources copied from submit_scfm_nopcf_all.sh (job of 2026-09-21).
#
# Full:   sbatch submit_scfm_unified.sh
# Smoke:  sbatch --partition=debug --time=0:30:00 --array=1 submit_scfm_unified.sh <gene_list>

set -euo pipefail
ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data
OUT_DIR=$ROOT/01_run_methods/output/scfm_unified
GENE_LIST=${1:-$ROOT/01_run_methods/output/scfm_shrink_all/genes_all.txt}   # 9,644 ENSG dirs (7 lack genotype files)
SCRIPT=$ROOT/01_run_methods/scripts/run_scfm_unified.py
[ -s "$GENE_LIST" ] || { echo "missing $GENE_LIST"; exit 1; }
mkdir -p "$OUT_DIR"

export TMPDIR=/scratch1/$USER/tmp
mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK

module purge
source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm_new

NR=$SLURM_ARRAY_TASK_ID
start=$(( 1 + 10 * (NR - 1) ))
stop=$(( start + 9 ))
echo "Array task $NR: genes $start..$stop of $GENE_LIST"

for IDX in $(seq $start $stop); do
    ID=$(sed "${IDX}q;d" "$GENE_LIST")
    [ -z "$ID" ] && continue
    python "$SCRIPT" "$ID" "$OUT_DIR" || echo "ERR $ID"
done

echo "Array task $NR done"
