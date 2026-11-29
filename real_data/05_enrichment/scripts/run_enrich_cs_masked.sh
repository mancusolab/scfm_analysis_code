#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=main
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --job-name=enrich_cs_masked
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/05_enrichment/logs/enrich_cs_masked.%j.out
# Figure 5A regression with PIP / PIP masked to credible sets / 0-1 membership on the
# 2,560 common eGenes (user 2026-10-06). UNIVERSE overridable.
set -uo pipefail
RD=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data
UNIVERSE=${UNIVERSE:-$RD/05_enrichment/output/cs_rank/egenes_common_3methods.txt}
OUT=$RD/05_enrichment/output/cs_rank
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
module purge
set +u; source /home1/crui/anaconda3/etc/profile.d/conda.sh; conda activate scfm_new; set -u
python "$RD/05_enrichment/scripts/enrich_cs_masked.py" "$UNIVERSE" "$OUT"
set +u; conda deactivate; set -u
module purge; module load gcc/13.3.0 r/4.4.2
export R_LIBS_USER=$HOME/R/scfm_v2_libs/4.4:$HOME/R/x86_64-pc-linux-gnu-library/4.4
Rscript "$RD/05_enrichment/scripts/plot_enrichment_masked.R"
