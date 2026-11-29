#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=main
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --array=1-48
#SBATCH --job-name=cafeh_activity
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/logs/cafeh_activity_%a.out

# CAFEH with per-cell-type activity on the 5-method eGene union (4,788 genes;
# 06_entropy/output/egenes_union_5methods.txt) for the exploratory 5-method
# effects-per-cell-type panel (2026-10-06). Same fit as the legacy 2026-04 run;
# see run_cafeh_activity.py. GENES / PER overridable; skip-if-done per gene.
# Smoke: PER=10 sbatch --partition=debug --time=0:20:00 --array=1 submit_cafeh_activity.sh

set -uo pipefail
RD=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data
GENES=${GENES:-$RD/06_entropy/output/egenes_union_5methods.txt}
PER=${PER:-100}
OUT=$RD/01_run_methods/output/cafeh_activity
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
    python "$RD/01_run_methods/scripts/run_cafeh_activity.py" "$ID" "$OUT" || echo "ERR cafeh $ID"
done
echo "Array task $NR done"
