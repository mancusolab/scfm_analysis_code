#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=main
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --job-name=fig45_unified
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/06_method_comparison/logs/fig45_unified.%j.out
# Figures 4 A-E and 5 A-B draft from the unified rerun. Thin batch wrapper
# around build_fig45_unified_draft.sh; submit with
#   sbatch --dependency=afterany:<enrichment array job> render_fig45_unified.sbatch
set -euo pipefail
export TMPDIR=/scratch1/$USER/tmp; mkdir -p "$TMPDIR"
bash /project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/06_method_comparison/scripts/build_fig45_unified_draft.sh
