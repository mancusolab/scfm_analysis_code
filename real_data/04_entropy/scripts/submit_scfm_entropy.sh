#!/bin/sh
#SBATCH --time=4:00:00
#SBATCH --mem=20Gb
#SBATCH --array=1-256
#SBATCH --partition=conti
#SBATCH --job-name=scfm_entropy
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/04_entropy/logs/scfm_entropy_%a.out
#SBATCH --error=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/04_entropy/logs/scfm_entropy_%a.err

source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm_new

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

NR=${SLURM_ARRAY_TASK_ID:-$1}

ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/04_entropy
GENE_LIST=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/02_egenes/output/common_egenes_all_4methods_pruned_postfix.tsv
OUT_DIR=$ROOT/output/per_gene
SCRIPT=$ROOT/scripts/run_scfm_entropy.py
TOTAL=$(wc -l < "$GENE_LIST")

mkdir -p "$OUT_DIR"

# 10 genes per array task -> 256 tasks cover 2553 consensus genes
start=$(( 1 + 10 * (NR - 1) ))
stop=$(( start + 9 ))

echo "Array task $NR: genes $start..$stop  (total=$TOTAL)"

for IDX in $(seq $start $stop); do
    [ $IDX -gt $TOTAL ] && break
    ID=$(sed "${IDX}q;d" "$GENE_LIST")
    [ -z "$ID" ] && continue

    OUT=$OUT_DIR/${ID}.entropy.tsv
    if [ -f "$OUT" ]; then
        echo "Skip $ID (output exists)"
        continue
    fi

    python "$SCRIPT" "$ID" "$OUT_DIR" || echo "ERR $ID"
done

echo "Array task $NR done"
