#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --time=4:00:00
#SBATCH --mem=8Gb
#SBATCH --array=1-260
#SBATCH --partition=main
#SBATCH --job-name=enrich_4methods
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/05_enrichment/logs/enrich_%a.out
#SBATCH --error=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/05_enrichment/logs/enrich_%a.err

module purge
source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm_new

NR=${SLURM_ARRAY_TASK_ID:-$1}

ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/05_enrichment
# GENE_LIST / OUT_DIR overridable (sbatch --export=ALL,GENE_LIST=...,OUT_DIR=...)
# for side-by-side drafts; defaults = canonical. CASE draft 2026-09-29:
#   GENE_LIST=04_egenes/output/with_case/common_egenes_4methods_case.tsv
#   OUT_DIR=05_enrichment/output/with_case/per_gene
GENE_LIST=${GENE_LIST:-/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/04_egenes/output/common_egenes_all_4methods_pruned_postfix.tsv}
OUT_DIR=${OUT_DIR:-$ROOT/output/per_gene}
mkdir -p "$OUT_DIR"
SCRIPT=$ROOT/scripts/enrich_per_gene.py
TOTAL=$(wc -l < "$GENE_LIST")

# 10 genes per array task → 260 tasks cover up to 2600 genes (tasks past TOTAL exit at once)
start=$(( 1 + 10 * (NR - 1) ))
stop=$(( start + 9 ))

echo "Array task $NR: genes $start..$stop  (total=$TOTAL)"

for IDX in $(seq $start $stop); do
    [ $IDX -gt $TOTAL ] && break
    ID=$(sed "${IDX}q;d" "$GENE_LIST")
    [ -z "$ID" ] && continue

    OUT=$OUT_DIR/${ID}.enrichment.tsv
    if [ -f "$OUT" ]; then
        echo "Skip $ID (output exists)"
        continue
    fi

    python "$SCRIPT" --gene "$ID" --out "$OUT" || echo "ERR $ID"
done

echo "Array task $NR done"
