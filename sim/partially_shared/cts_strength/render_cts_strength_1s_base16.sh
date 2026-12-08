#!/bin/bash
# 2026-10-25: re-render sim_cts_strength_1s_final_with_case.png at base_size 16,
# 22 x 18 cm (§9.2.2 A|B combiner input). Run combine_cts_strength_1s_final_with_case.py after.
#SBATCH --job-name=cts1s_b16
#SBATCH --partition=debug
#SBATCH --time=0:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/sim_partially_shared/logs_cts1s/render_cts_strength_1s_base16_%j.out

module purge
module load gcc/13.3.0
module load r/4.4.2

ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2
bash $ROOT/sim/_style/check_fdr_labels.sh || exit 1
Rscript $ROOT/sim/partially_shared/cts_strength/compare_methods_cts_strength_1s_final_with_case.R
