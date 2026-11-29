#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=main
#SBATCH --time=1:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --array=1-965%100
#SBATCH --job-name=scfm_nopcf_all
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/logs/scfm_nopcf_all.%A_%a.out

# scFM on ALL OneK1K genes WITHOUT the pcf = 0.8 max_diag filter (user decision
# 2026-09-21: pcf retired, check_null_threshold = 0 is the only effect filter),
# at s = 0 (no shrinkage) and one prior-shrinkage value, so the still-open
# shrinkage decision needs no further rerun. Writes the canonical-layout CS file
# AND the per-SNP PIP file, i.e. the replacement for BOTH
# 01_run_methods/output/scfm_cs/ and scfm_pip_all/ once promoted:
#   scfm_nopcf_all/s0/     <gene>.check_null.cs.tsv  +  <gene>.scfm.checknull.pip.all.tsv  +  <gene>.fit.tsv
#   scfm_nopcf_all/s<S>/   same, with prior shrinkage
# Driver: experiments/prior_shrink_pilot/scripts/run_scfm_shrink.py --pcf none
# (scFM from the `prior-shrink` worktree, asserted; the pinned package and the
# canonical outputs are not touched). 10 genes per task, skip-if-exists.
# Usage:  sbatch submit_scfm_nopcf_all.sh <S>      e.g.  sbatch submit_scfm_nopcf_all.sh 0.05
# Smoke:  sbatch --partition=debug --array=1 submit_scfm_nopcf_all.sh 0.05

set -euo pipefail
S=${1:?usage: sbatch submit_scfm_nopcf_all.sh <shrink>}
ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data
OUT_DIR=$ROOT/01_run_methods/output/scfm_nopcf_all
GENE_LIST=$ROOT/01_run_methods/output/scfm_shrink_all/genes_all.txt   # 9,644 ENSG dirs (7 lack genotype files)
SCRIPT=$ROOT/experiments/prior_shrink_pilot/scripts/run_scfm_shrink.py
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
echo "Array task $NR: genes $start..$stop, shrink 0,$S, pcf none"

for IDX in $(seq $start $stop); do
    ID=$(sed "${IDX}q;d" "$GENE_LIST")
    [ -z "$ID" ] && continue
    python "$SCRIPT" "$ID" "$OUT_DIR" --shrink "0,$S" --pcf none || echo "ERR $ID"
done

echo "Array task $NR done"
