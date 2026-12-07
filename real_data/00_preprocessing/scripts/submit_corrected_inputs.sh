#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=main
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --array=1-20
#SBATCH --job-name=corrected_inputs
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/00_preprocessing/logs/corrected_inputs.%A_%a.out

# Corrected fine-mapping inputs for all OneK1K genes
# (docs/real_data_resid_fix_rerun.md): <ID>.pheno.resid.m.tsv rebuilt with each
# cell type's own covariates (PC1-7_QTL + sex + age); genotype residuals, .bim
# and cell_types.txt symlinked to the legacy gene folder. The builder asserts
# that it reproduces the stored residuals under the legacy rule before writing.
# Output: 00_preprocessing/output/inputs_corrected/<ID>/ ; nothing existing is
# changed. 500 genes per task, skip-if-exists.
#
# Full:   sbatch submit_corrected_inputs.sh
# Smoke:  PER=20 sbatch --partition=debug --time=0:20:00 --array=1 submit_corrected_inputs.sh
# After:  stack the check files (command in the doc).

set -uo pipefail
ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data
GENE_LIST=${GENE_LIST:-$ROOT/00_preprocessing/output/genes_all.txt}   # 9,644 ENSG dirs (7 lack genotype files)
OUT=$ROOT/00_preprocessing/output/inputs_corrected
LEG=/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype
BUILDER=$ROOT/experiments/resid_fix_pilot/scripts/make_corrected_inputs.py
PER=${PER:-500}
[ -s "$GENE_LIST" ] || { echo "missing $GENE_LIST"; exit 1; }
mkdir -p "$OUT"

export TMPDIR=/scratch1/$USER/tmp; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1

module purge
set +u; source /home1/crui/anaconda3/etc/profile.d/conda.sh; conda activate scfm_new; set -u

NR=${SLURM_ARRAY_TASK_ID:-1}
TOTAL=$(wc -l < "$GENE_LIST")
start=$(( 1 + PER * (NR - 1) )); stop=$(( start + PER - 1 ))
echo "Array task $NR: genes $start..$stop of $TOTAL"
for IDX in $(seq $start $stop); do
    [ $IDX -gt $TOTAL ] && break
    ID=$(sed -n "${IDX}p" "$GENE_LIST")
    [ -z "$ID" ] && continue
    [ -s "$OUT/$ID/$ID.resid_check.tsv" ] && { echo "Skip $ID"; continue; }
    if [ ! -f "$LEG/$ID/$ID.geno.resid.tsv" ] || [ ! -f "$LEG/$ID/$ID.pheno.resid.m.tsv" ]; then
        echo "NOINPUT $ID"; continue
    fi
    python "$BUILDER" "$ID" "$OUT" || echo "ERR $ID"
done
echo "Array task $NR done"
