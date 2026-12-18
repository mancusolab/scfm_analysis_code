#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=debug
#SBATCH --time=0:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --job-name=supp_enrich_class
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/06_method_comparison/logs/supp_enrich_class.%j.out
# S21: scFM enrichment by sharing class, on all scFM eGenes.
# Per-gene scFM enrichment = scFM rows of 03_enrichment/output/all_genes_enrichment_master.tsv
# (the Figure 4 gene list) + the per-gene files of output/sharing_class/per_gene_extras/
# (scFM eGenes outside that list). The extras come from the enrichment array,
# submitted first:
#   sbatch --array=1-<ceil(n/10)> \
#     --export=ALL,GENE_LIST=$SC/scfm_egenes_extra.txt,OUT_DIR=$SC/per_gene_extras \
#     03_enrichment/scripts/submit_enrichment.sh
set -euo pipefail
export TMPDIR=/scratch1/$USER/tmp; mkdir -p "$TMPDIR"
ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2
RD=$ROOT/real_data
ENR=$RD/03_enrichment
SC=$ENR/output/sharing_class
STAGED=$ROOT/output/real_data/supp
mkdir -p "$STAGED"

n_extra=$(wc -l < "$SC/scfm_egenes_extra.txt")
n_done=$(ls "$SC"/per_gene_extras/*.enrichment.tsv 2>/dev/null | wc -l)
echo "extra scFM eGenes: $n_extra   per-gene files: $n_done"
[ "$n_done" -eq "$n_extra" ] || { echo "per-gene enrichment of the extra genes incomplete"; exit 1; }

MASTER=$SC/all_genes_enrichment_scfm_egenes.tsv
awk -F'\t' 'FNR == 1 { if (NR == 1) print; next } $2 == "scfm"' \
  "$ENR/output/all_genes_enrichment_master.tsv" "$SC"/per_gene_extras/*.enrichment.tsv > "$MASTER"
n_genes=$(tail -n +2 "$MASTER" | cut -f1 | sort -u | wc -l)
n_scfm=$(wc -l < "$RD/02_egenes/output/egenes_scfm.txt")
echo "genes in $MASTER: $n_genes   scFM eGenes: $n_scfm"
[ "$n_genes" -eq "$n_scfm" ] || { echo "gene count differs from the scFM eGene list"; exit 1; }

module purge
set +u; source /home1/crui/anaconda3/etc/profile.d/conda.sh; conda activate scfm_new; set -u
python "$ENR/scripts/meta_by_sharing_class.py"
set +u; conda deactivate; set -u
module purge
module load gcc/13.3.0 r/4.4.2
export R_LIBS_USER=$HOME/R/scfm_v2_libs/4.4:$HOME/R/x86_64-pc-linux-gnu-library/4.4
Rscript "$ENR/scripts/plot_enrichment_sharing_class.R"
cp "$SC/enrichment_OR_scfm_by_sharing_class.png" "$STAGED/S21.enrichment_OR_scfm_by_sharing_class.png"
ls -la "$SC" | head -20
