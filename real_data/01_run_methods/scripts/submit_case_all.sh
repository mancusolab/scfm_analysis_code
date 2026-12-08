#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=main
#SBATCH --time=3:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --array=1-965%100
#SBATCH --job-name=case_real
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/logs/case_real.%A_%a.out

# CASE on ALL OneK1K genes (docs/real_data_stage01_case.md). Summary statistics
# are built per gene inside run_case_real.r from the residualized matrices, so
# nothing is precomputed. 10 genes per task, skip-if-meta-exists. Seed = line
# number of the gene in GENE_LIST.
# Inputs: corrected expression residuals, 00_preprocessing/output/inputs_corrected/
# (docs/real_data_resid_fix_rerun.md). Output: 01_run_methods/output/case/.
#
# Usage:  sbatch submit_case_all.sh
# Smoke:  GENE_LIST=<2-gene list> sbatch --partition=debug --time=0:59:00 --array=1 submit_case_all.sh

set -euo pipefail
ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data
OUT_DIR=${OUT_DIR:-$ROOT/01_run_methods/output/case}
GENE_LIST=${GENE_LIST:-$ROOT/00_preprocessing/output/genes_all.txt}   # 9,644 ENSG dirs (7 lack genotype files)
GENO_DIR=${SCFM_INPUT_ROOT:-$ROOT/00_preprocessing/output/inputs_corrected}
SCRIPT=$ROOT/01_run_methods/scripts/run_case_real.r
[ -s "$GENE_LIST" ] || { echo "missing $GENE_LIST"; exit 1; }
mkdir -p "$OUT_DIR"

export TMPDIR=/scratch1/$USER/tmp
mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

module purge
module load gcc/13.3.0
module load r/4.4.2

NR=${SLURM_ARRAY_TASK_ID:-1}
start=$(( 1 + 10 * (NR - 1) ))
stop=$(( start + 9 ))
echo "Array task $NR: genes $start..$stop of $(wc -l < "$GENE_LIST")"

for IDX in $(seq $start $stop); do
    ID=$(sed "${IDX}q;d" "$GENE_LIST")
    [ -z "$ID" ] && continue
    if [ -s "$OUT_DIR/$ID.case.meta.tsv" ]; then echo "Skip $ID (meta exists)"; continue; fi
    if [ ! -f "$GENO_DIR/$ID/$ID.geno.resid.tsv" ]; then echo "NOGENO $ID"; continue; fi
    t0=$SECONDS
    Rscript "$SCRIPT" "$ID" "$OUT_DIR" "$IDX" "$GENO_DIR" || echo "ERR $ID"
    echo "$ID wall=$(( SECONDS - t0 ))s"
done

echo "Array task $NR done"
