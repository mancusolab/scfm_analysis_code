#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=debug
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --job-name=finngen_harm
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/experiments/finngen_replication/logs/harmonise.%j.out

# FinnGen replication step 2 (experiments/finngen_replication/plan.md):
# collect the credible set SNPs of the four methods, lift b37 -> GRCh38, and
# pull the matching gene x SNP rows from the FinnGen level 1 nominal files.
# Output: experiments/finngen_replication/output/harmonised/
#
# Run:    sbatch submit_harmonise.sh
# Smoke:  sbatch submit_harmonise.sh <gene list> <output dir>

set -euo pipefail
V2=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data
ROOT=$V2/experiments/finngen_replication
GENE_LIST=${1:-$V2/00_preprocessing/output/genes_all.txt}
OUT=${2:-$ROOT/output/harmonised}
LIFTOVER=/project2/gazal_569/DATA/S2G/ENCODE4/ENCODE_agnostic/liftOver
CHAIN=/project2/gazal_569/DATA/ldsc/reference_files/bed_hg38/hg19ToHg38.over.chain.gz

module purge
module load gcc/13.3.0 python/3.11.9 htslib/1.19.1
mkdir -p "$OUT"

python3 $ROOT/scripts/collect_cs_snps.py \
  --gene-list "$GENE_LIST" \
  --geno-dir $V2/00_preprocessing/output/inputs_corrected \
  --scfm-dir $V2/01_run_methods/output/scfm \
  --susie-dir $V2/01_run_methods/output/susie \
  --mvsusie-dir $V2/01_run_methods/output/mvsusie \
  --case-dir $V2/01_run_methods/output/case \
  --out-dir "$OUT"

$LIFTOVER "$OUT/cs_snps.b37.bed" $CHAIN "$OUT/cs_snps.hg38.bed" "$OUT/cs_snps.unmapped.bed"

python3 $ROOT/scripts/match_finngen.py \
  --cs-snps "$OUT/cs_snps.tsv" \
  --lifted "$OUT/cs_snps.hg38.bed" \
  --finngen-dir $ROOT/data/finngen_l1_nominal \
  --finngen-cis-dir $ROOT/data/finngen_l1_cis \
  --tabix "$(which tabix)" \
  --out-dir "$OUT" \
  --threads $SLURM_CPUS_PER_TASK
