#!/bin/bash
#SBATCH --time=0:30:00
#SBATCH --mem=6Gb
#SBATCH --array=1
#SBATCH --partition=debug   # conti retired; debug for a ~1 min render (2026-11-03)

# Stage 4 -- renders the 5-method overspec_L_final figure.
module purge
module load gcc/13.3.0
module load r/4.4.2

# §9.2.1 label guard: figures must say FDR, not FDP (fails fast).
bash /project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style/check_fdr_labels.sh || exit 1

Rscript "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/all_shared/overspec_L/compare_methods_overspec_L_final_with_case.R"
