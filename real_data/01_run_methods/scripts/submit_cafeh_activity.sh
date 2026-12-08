#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=main
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --array=1-97
#SBATCH --job-name=cafeh_activity
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/logs/cafeh_activity_%a.out

# CAFEH with per-cell-type activity on all OneK1K genes (credible sets for the
# CAFEH eGene call and the five-method panels); fit in run_cafeh_activity.py.
# Inputs: corrected expression residuals, 00_preprocessing/output/inputs_corrected/
# (docs/real_data_resid_fix_rerun.md). Output: 01_run_methods/output/cafeh/.
# GENES / PER overridable; 100 genes per task; skip-if-done per gene.
# Smoke: PER=10 sbatch --partition=debug --time=0:20:00 --array=1 submit_cafeh_activity.sh

set -uo pipefail
RD=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data
GENES=${GENES:-$RD/00_preprocessing/output/genes_all.txt}   # 9,644 ENSG dirs (7 lack genotype files)
INPUTS=${SCFM_INPUT_ROOT:-$RD/00_preprocessing/output/inputs_corrected}
PER=${PER:-100}
OUT=$RD/01_run_methods/output/cafeh
mkdir -p "$OUT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export TMPDIR=/scratch1/$USER/tmp; mkdir -p "$TMPDIR"

module purge
set +u; source /home1/crui/anaconda3/etc/profile.d/conda.sh; conda activate scfm_new; set -u

NR=${SLURM_ARRAY_TASK_ID:-1}
TOTAL=$(wc -l < "$GENES")
start=$(( 1 + PER * (NR - 1) )); stop=$(( start + PER - 1 ))
echo "Array task $NR: genes $start..$stop (total=$TOTAL)"
for IDX in $(seq $start $stop); do
    [ $IDX -gt $TOTAL ] && break
    ID=$(sed -n "${IDX}p" "$GENES")
    [ -z "$ID" ] && continue
    [ -s "$OUT/$ID.cafeh.meta.tsv" ] && { echo "Skip $ID"; continue; }
    [ -f "$INPUTS/$ID/$ID.pheno.resid.m.tsv" ] || { echo "NOINPUT $ID"; continue; }
    python "$RD/01_run_methods/scripts/run_cafeh_activity.py" "$ID" "$OUT" "$INPUTS" || echo "ERR cafeh $ID"
done
echo "Array task $NR done"
