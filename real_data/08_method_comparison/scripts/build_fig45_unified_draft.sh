#!/bin/bash
# Figure 4 A-E, and the TSS-distance tables behind Figure S16 and the
# supplementary tables, from the unified scFM / SuSiE rerun of 2026-11-09
# (docs/real_data_stage01_unified_rerun.md). Staged draft: everything is
# written under <draft> = real_data/08_method_comparison/output/unified_2026_11/;
# nothing canonical or promoted is overwritten.
#   1. call_egenes.py                        eGene lists                  -> <draft>/04_egenes/
#   2. aggregate_3panel.py                   4 B / 4 C                    -> <draft>/08_method_comparison/
#   3. aggregate_susie_cs_by_celltype.py,
#      aggregate_cs_by_celltype_4methods.py  4 D (scFM eGene universe)    -> <draft>/06_entropy/
#   4. aggregate_tss_distance_cs_permethod.py, summarize_...              -> <draft>/06_tss_distance/
#   5. meta_analyze.py on <draft>/05_enrichment/per_gene/  (4 E)          -> <draft>/05_enrichment/
#      (per-gene shards come from submit_enrichment.sh, submitted first:
#       sbatch --export=ALL,OUT_DIR=<draft>/05_enrichment/per_gene submit_enrichment.sh)
#   6. plot_fig4_ABC.R, plot_fig4_DE.R                                    -> <draft>/figures/
# The readers default to 01_run_methods/output/{scfm,susie}_unified/.
# Enrichment gene list = the canonical 2,553-gene list of the 2026-04-29 run
# (unchanged, so that only the PIP inputs differ from the current panel).
set -euo pipefail
ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2
RD=$ROOT/real_data
DRAFT=${DRAFT:-$RD/08_method_comparison/output/unified_2026_11}
GENES=${GENES:-$RD/04_egenes/output/common_egenes_all_4methods_pruned_postfix.tsv}
mkdir -p "$DRAFT"/{04_egenes,08_method_comparison,06_entropy,06_tss_distance,05_enrichment,figures}
n_genes=$(wc -l < "$GENES"); n_done=$(ls "$DRAFT"/05_enrichment/per_gene/*.enrichment.tsv 2>/dev/null | wc -l)
echo "enrichment genes: $n_genes   per-gene files: $n_done"
[ "$n_done" -ge "$n_genes" ] || { echo "per-gene enrichment incomplete"; exit 1; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
module purge
set +u; source /home1/crui/anaconda3/etc/profile.d/conda.sh; conda activate scfm_new; set -u

echo "== eGene calls"
OUT_DIR=$DRAFT/04_egenes python "$RD/04_egenes/scripts/call_egenes.py"
echo "== 4 B / 4 C"
OUT_DIR=$DRAFT/08_method_comparison python "$RD/08_method_comparison/scripts/aggregate_3panel.py"
echo "== 4 D"
EGENES_SCFM=$DRAFT/04_egenes/egenes_scfm.txt OUT_DIR=$DRAFT/06_entropy \
  python "$RD/06_entropy/scripts/aggregate_susie_cs_by_celltype.py"
python "$RD/06_entropy/scripts/aggregate_cs_by_celltype_4methods.py" \
  "$DRAFT/04_egenes/egenes_scfm.txt" "$DRAFT/06_entropy" scfm_egenes
echo "== TSS distance tables"
EGENES_DIR=$DRAFT/04_egenes OUT_FILE=$DRAFT/06_tss_distance/all_cs_pip_with_tss_distance_permethod.tsv \
  python "$RD/06_tss_distance/scripts/aggregate_tss_distance_cs_permethod.py"
IN_TSV=$DRAFT/06_tss_distance/all_cs_pip_with_tss_distance_permethod.tsv \
  OUT_CSV=$DRAFT/06_tss_distance/tss_distance_bins_summary_cs_permethod.csv \
  python "$RD/06_tss_distance/scripts/summarize_tss_bins_cs_permethod.py"
echo "== 4 E meta-analysis"
ENRICH_OUT=$DRAFT/05_enrichment python "$RD/05_enrichment/scripts/meta_analyze.py"

echo "== plots"
set +u; conda deactivate; set -u
module purge
module load gcc/13.3.0 r/4.4.2
export R_LIBS_USER=$HOME/R/scfm_v2_libs/4.4:$HOME/R/x86_64-pc-linux-gnu-library/4.4
FIG=$DRAFT/figures
EGENE_DIR=$DRAFT/04_egenes IN_DIR=$DRAFT/08_method_comparison OUT_DIR=$FIG \
  Rscript "$RD/08_method_comparison/scripts/plot_fig4_ABC.R"
SUSIE_TSV=$DRAFT/06_entropy/susie_cs_count_by_celltype.tsv \
  PER_GENE_TSV=$DRAFT/06_entropy/cs_per_gene_by_celltype_4methods_scfm_egenes.tsv \
  SCFM_EGENES=$DRAFT/04_egenes/egenes_scfm.txt \
  ENRICH_TSV=$DRAFT/05_enrichment/meta_enrichment_by_method_anno.tsv OUT_DIR=$FIG \
  Rscript "$RD/08_method_comparison/scripts/plot_fig4_DE.R"
EGENE_DIR=$DRAFT/04_egenes IN_DIR=$DRAFT/08_method_comparison \
  SUSIE_TSV=$DRAFT/06_entropy/susie_cs_count_by_celltype.tsv \
  PER_GENE_TSV=$DRAFT/06_entropy/cs_per_gene_by_celltype_4methods_scfm_egenes.tsv \
  SCFM_EGENES=$DRAFT/04_egenes/egenes_scfm.txt \
  ENRICH_TSV=$DRAFT/05_enrichment/meta_enrichment_by_method_anno.tsv OUT_DIR=$FIG \
  Rscript "$RD/08_method_comparison/scripts/plot_fig4.R"
ls -la "$FIG"/*.png
