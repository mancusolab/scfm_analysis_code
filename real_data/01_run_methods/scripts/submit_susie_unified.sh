#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=main
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --array=1-965%100
#SBATCH --job-name=susie_unified
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/logs/susie_unified.%A_%a.out

# SuSiE (susieR, refine = TRUE, one fit per cell type) on all OneK1K genes,
# writing stacked + per-cell-type credible sets and per-SNP PIPs from the same
# fit; real-data PIP across cell types = maximum (user decisions 2026-11-09,
# docs/real_data_stage01_unified_rerun.md).
# Output: 01_run_methods/output/susie_unified/  (new directory; the legacy
# genotype/<gene>/ files are not touched). 10 genes per task, skip-if-exists.
# Memory copied from run_susie_refine_rerun_2026_04.sh; --time set from the
# smoke test of 2026-11-09 (8 genes in 3.6 min, 10-15 s per gene).
#
# Full:   sbatch submit_susie_unified.sh
# Smoke:  sbatch --partition=debug --time=1:00:00 --array=1 submit_susie_unified.sh <gene_list>

set -euo pipefail
ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data
OUT_DIR=$ROOT/01_run_methods/output/susie_unified
GENE_LIST=${1:-$ROOT/01_run_methods/output/scfm_shrink_all/genes_all.txt}   # 9,644 ENSG dirs (7 lack genotype files)
GENO_DIR=/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype
SCRIPT=$ROOT/01_run_methods/scripts/run_susie_unified.R
[ -s "$GENE_LIST" ] || { echo "missing $GENE_LIST"; exit 1; }
mkdir -p "$OUT_DIR"

export TMPDIR=/scratch1/$USER/tmp
mkdir -p "$TMPDIR"

module purge
module load gcc/13.3.0
module load r/4.4.2

NR=$SLURM_ARRAY_TASK_ID
start=$(( 1 + 10 * (NR - 1) ))
stop=$(( start + 9 ))
echo "Array task $NR: genes $start..$stop of $GENE_LIST"

for IDX in $(seq $start $stop); do
    ID=$(sed "${IDX}q;d" "$GENE_LIST")
    [ -z "$ID" ] && continue
    if [ ! -f "$GENO_DIR/$ID/$ID.geno.resid.tsv" ] || [ ! -f "$GENO_DIR/$ID/$ID.pheno.resid.m.tsv" ]; then
        echo "ERR $ID: missing residualised inputs"
        continue
    fi
    Rscript "$SCRIPT" "$ID" "$OUT_DIR" || echo "ERR $ID"
done

echo "Array task $NR done"
