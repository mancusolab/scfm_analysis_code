#!/bin/bash
#SBATCH --time=2:00:00
#SBATCH --mem=6Gb
#SBATCH --array=1
#SBATCH --partition=main
#SBATCH --account=nmancuso_8

module purge
module load gcc/13.3.0
module load r/4.4.2

SCRIPTDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/partially_shared/cts_strength
# §9.2.1 label guard: figures must say FDR, not FDP (fails fast).
bash /project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style/check_fdr_labels.sh || exit 1

Rscript "$SCRIPTDIR/compare_methods_cts_strength_1s_final_with_case.R"
