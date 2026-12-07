#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=main
#SBATCH --time=3:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --array=1-965%100
#SBATCH --job-name=mvsusie_unified
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/logs/mvsusie_unified.%A_%a.out

# mvSuSiE on all OneK1K genes, ONE fit per gene writing credible sets, per-SNP
# PIP and per-credible-set lfsr (run_mvsusie_unified.r;
# docs/real_data_resid_fix_rerun.md).
# Inputs: corrected expression residuals, 00_preprocessing/output/inputs_corrected/.
# Output: 01_run_methods/output/mvsusie/. 10 genes per task, skip-if-done.
# R 4.4.2 module; mvsusieR and mashr from the user R library.
#
# Full:   sbatch submit_mvsusie_unified.sh
# Smoke:  sbatch --partition=debug --time=1:00:00 --array=1 submit_mvsusie_unified.sh <gene_list>

set -uo pipefail
ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data
OUT_DIR=$ROOT/01_run_methods/output/mvsusie
export SCFM_INPUT_ROOT=${SCFM_INPUT_ROOT:-$ROOT/00_preprocessing/output/inputs_corrected}
GENE_LIST=${1:-$ROOT/00_preprocessing/output/genes_all.txt}   # 9,644 ENSG dirs (7 lack genotype files)
SCRIPT=$ROOT/01_run_methods/scripts/run_mvsusie_unified.r
[ -s "$GENE_LIST" ] || { echo "missing $GENE_LIST"; exit 1; }
mkdir -p "$OUT_DIR"

export TMPDIR=/scratch1/$USER/tmp; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

module purge
module load gcc/13.3.0
module load r/4.4.2

NR=${SLURM_ARRAY_TASK_ID:-1}
start=$(( 1 + 10 * (NR - 1) ))
stop=$(( start + 9 ))
echo "Array task $NR: genes $start..$stop of $GENE_LIST"

for IDX in $(seq $start $stop); do
    ID=$(sed "${IDX}q;d" "$GENE_LIST")
    [ -z "$ID" ] && continue
    [ -f "$OUT_DIR/$ID.mvsusie.done" ] && { echo "Skip $ID"; continue; }
    [ -f "$SCFM_INPUT_ROOT/$ID/$ID.pheno.resid.m.tsv" ] || { echo "NOINPUT $ID"; continue; }
    t0=$SECONDS
    Rscript "$SCRIPT" "$ID" "$OUT_DIR" || echo "ERR $ID"
    echo "$ID wall=$(( SECONDS - t0 ))s"
done

echo "Array task $NR done"
