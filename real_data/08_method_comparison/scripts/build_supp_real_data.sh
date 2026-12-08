#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=debug
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --job-name=supp_real_data
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/08_method_comparison/logs/supp_real_data.%j.out
# Real-data supplementary figures from the fits on the corrected expression
# residuals (docs/real_data_resid_fix_rerun.md; numbering MASTER 3b):
#   S13 credible sets per eGene, scFM and mvSuSiE
#   S14 scFM credible-set variants by signed distance to the TSS
#   S15 eGenes per method, five methods
#   S16 fine-mapped effects per cell type, five methods, own eGenes
#   S17 sign concordance of shared effects per cell type pair
#   S18 mvSuSiE credible sets by sharing class
#   S19 upset plots, SuSiE signals and mvSuSiE credible sets
#   S20 scFM effects by sharing class, cell-type-specific effects per cell type
#   S22 sharing pattern between the first two effects of an eGene
#   S23 PTPN2: scFM p_i and mvSuSiE lfsr per cell type
# S21 (enrichment by sharing class) needs per-gene enrichment for the scFM
# eGenes outside the Figure 4 gene list: build_supp_enrichment_sharing_class.sh.
# Tables and figures go to each stage's output/; a copy of every figure goes
# to output/real_data/supp/ under its S number. Nothing in figures/ is touched.
set -euo pipefail
export TMPDIR=/scratch1/$USER/tmp; mkdir -p "$TMPDIR"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2
RD=$ROOT/real_data
EG=$RD/04_egenes/output
ENT=$RD/06_entropy
TSS=$RD/06_tss_distance
MC=$RD/08_method_comparison
CTS=$RD/12_ct_sharing
STAGED=$ROOT/output/real_data/supp
mkdir -p "$STAGED" "$TSS/output" "$MC/output/five_methods/figures" "$MC/logs"

module purge
set +u; source /home1/crui/anaconda3/etc/profile.d/conda.sh; conda activate scfm_new; set -u

echo "== [S15] five-method eGenes and credible sets per eGene (background)"
python "$MC/scripts/aggregate_5methods_egenes_cscount.py" > "$MC/logs/supp_5methods.$SLURM_JOB_ID.log" 2>&1 &
PID5=$!
echo "== [S14] TSS distance table (background)"
( python "$TSS/scripts/aggregate_tss_distance_cs_permethod.py" \
  && python "$TSS/scripts/summarize_tss_bins_cs_permethod.py" ) > "$MC/logs/supp_tss.$SLURM_JOB_ID.log" 2>&1 &
PIDT=$!
echo "== [S22] effect pair sharing (background)"
python "$ENT/scripts/classify_effect_pair_sharing.py" > "$MC/logs/supp_effect_pair.$SLURM_JOB_ID.log" 2>&1 &
PIDP=$!

# S13 reads 08_method_comparison/output/cs_count_per_egene_summary.csv (Figure 4 run).
test -s "$MC/output/cs_count_per_egene_summary.csv"
echo "== [S18, S19] membership tables"
python "$ENT/scripts/build_membership_susie_mvsusie.py" susie   "$EG/egenes_susie.txt"   "$ENT/output/membership_susie.tsv"
python "$ENT/scripts/build_membership_susie_mvsusie.py" mvsusie "$EG/egenes_mvsusie.txt" "$ENT/output/membership_mvsusie.tsv"
echo "== [S17] sign concordance"
python "$CTS/scripts/aggregate_ct_sign_concordance.py"

wait $PID5; cat "$MC/logs/supp_5methods.$SLURM_JOB_ID.log"
echo "== [S16] effects per cell type, union of the five eGene lists, then own eGenes"
sort -u "$EG"/egenes_{susie,mvsusie,case,scfm}.txt "$MC/output/five_methods/egenes_cafeh.txt" \
  | grep -v '^$' > "$ENT/output/egenes_union_5methods.txt"
wc -l "$ENT/output/egenes_union_5methods.txt"
WITH_CAFEH=1 python "$ENT/scripts/aggregate_cs_by_celltype_4methods.py" \
  "$ENT/output/egenes_union_5methods.txt" "$ENT/output" union5
python "$ENT/scripts/restrict_cs_by_celltype_to_own_egenes.py" union5 own5
echo "== [S23] PTPN2 active cell types"
python "$RD/10_case_studies/PTPN2/scripts/plot_ptpn2_active_celltypes.py" \
  "$RD/10_case_studies/PTPN2/output/celltype_icons" "$STAGED/S23.ptpn2_active_celltypes_panelC"
wait $PIDT; cat "$MC/logs/supp_tss.$SLURM_JOB_ID.log"
wait $PIDP; cat "$MC/logs/supp_effect_pair.$SLURM_JOB_ID.log"
set +u; conda deactivate; set -u

echo "== plots"
module purge
module load gcc/13.3.0 r/4.4.2
export R_LIBS_USER=$HOME/R/scfm_v2_libs/4.4:$HOME/R/x86_64-pc-linux-gnu-library/4.4
METHODS=scfm,mv_susie OUT=$MC/output/methods_panelD_cs_count_per_egene.png Rscript "$MC/scripts/plot_panelD_cs_count.R"
Rscript "$TSS/scripts/plot_scfm_tss_signed_standalone.R"
PANEL=A IN_DIR=$MC/output/five_methods Rscript "$MC/scripts/plot_5methods_egenes_cscount.R"
METHODS=scfm,mv_susie,susie,case,cafeh Rscript "$ENT/scripts/plot_cs_per_celltype_4methods.R" --tag=own5
Rscript "$CTS/scripts/plot_ct_sign_concordance_moon.R"
Rscript "$ENT/scripts/plot_sharing_class_methods.R" mvsusie
Rscript "$ENT/scripts/plot_upset_celltype_methods.R"
Rscript "$ENT/scripts/plot_characterizing_ct_sharing.R"
Rscript "$ENT/scripts/plot_effect_pair_sharing.R"

echo "== staged copies"
cp "$MC/output/methods_panelD_cs_count_per_egene.png"                "$STAGED/S13.methods_panelD_cs_count_per_egene.png"
cp "$TSS/output/scfm_tss_distance_signed.png"                        "$STAGED/S14.scfm_tss_distance_signed.png"
cp "$MC/output/five_methods/figures/methods_5methods_egenes.png"     "$STAGED/S15.methods_5methods_egenes.png"
cp "$ENT/output/cs_per_celltype_4methods_own5.png"                   "$STAGED/S16.cs_per_celltype_4methods_own5.png"
cp "$CTS/output/sign_concordance/ct_sign_concordance_moon.png"       "$STAGED/S17.ct_sign_concordance_moon.png"
cp "$ENT/output/ct_sharing_class_mvsusie.png"                        "$STAGED/S18.ct_sharing_class_mvsusie.png"
cp "$ENT/output/upset_celltype_susie_mvsusie.png"                    "$STAGED/S19.upset_celltype_susie_mvsusie.png"
cp "$ENT/output/characterizing_CT_sharing.png"                       "$STAGED/S20.characterizing_CT_sharing.png"
cp "$ENT/output/effect_pair_sharing/effect_pair_sharing_percent.png" "$STAGED/S22.effect_pair_sharing_percent.png"
ls -la "$STAGED"
