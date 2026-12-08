#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=main
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --job-name=perm_null_select
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/experiments/perm_null/geno_perm/logs/select_discordant.%j.out

# Gene list of the genotype-shuffled permutation null (docs/real_data_perm_null.md):
# consensus eGenes whose credible-set count differs between the four methods.
# SuSiE's count needs lead-SNP LD from geno.resid.tsv, hence a job, not the login node.

set -uo pipefail
SCRIPTS=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/experiments/perm_null/scripts
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export PYTHONDONTWRITEBYTECODE=1

module purge
set +u; source /home1/crui/anaconda3/etc/profile.d/conda.sh; conda activate scfm_new; set -u
cd "$SCRIPTS" && python select_cs_discordant_genes.py
