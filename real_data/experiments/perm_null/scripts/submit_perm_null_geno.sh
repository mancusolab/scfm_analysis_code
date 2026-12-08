#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=main
#SBATCH --time=8:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --array=1
#SBATCH --job-name=perm_null_geno
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/experiments/perm_null/geno_perm/logs/perm_null_geno.%A_%a.out

# Genotype-shuffled permutation null on OneK1K (docs/real_data_perm_null.md).
# Donor rows of the raw genotype are permuted and
# the unpermuted covariates regressed out again, so every credible set reported
# is a false positive. Two expression arms on the SAME permutation:
#   stored      canonical pheno.resid.m
#   recomputed  expression re-residualised with each cell type's own covariates
# All four methods run with their real-data settings:
#   CASE     01_run_methods/scripts/run_case_real.r           (locked scoring)
#   mvSuSiE  legacy run_mvSuSiE_on_real_data.r, unmodified    (run in the permuted gene dir)
#   SuSiE    legacy run_susie_celltype_cs.R, unmodified       (same susie() call as
#            run_susie_with_refine.R; keeps the cell-type label the signal merge needs)
#   scFM     run_scfm_shrink.py --shrink 0 --pcf none         (= scfm_nopcf_all/s0 config)
# GENES: tsv with a header, gene in column 1. PER genes per task; a gene whose
# counts row exists for an arm is skipped for that arm.
# Permuted inputs and full method outputs live on /scratch1 and are removed per
# task; kept in the repo: one counts TSV and one tar of credible-set files per
# (arm, task).
# Smoke: sbatch --partition=debug --time=0:59:00 --array=1 submit_perm_null_geno.sh
# Full:  sbatch --array=1-<ceil(n_genes / PER)>%100 submit_perm_null_geno.sh

set -uo pipefail
RD=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data
EXP=$RD/experiments/perm_null
GP=$EXP/geno_perm
GENES=${GENES:-$GP/genes_discordant.tsv}
PER=${PER:-5}
ARMS=${ARMS:-"stored recomputed"}
DATA=/scratch1/$USER/perm_null_geno
OUT=$GP/output
LEG=$RD/01_run_methods/scripts
SEED_BASE=18000000          # MASTER section 9.7
export TMPDIR=/scratch1/$USER/tmp; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export PYTHONDONTWRITEBYTECODE=1

NR=${SLURM_ARRAY_TASK_ID:-1}
KEEP=$DATA/keep_$NR
for ARM in $ARMS; do mkdir -p "$OUT/$ARM/counts" "$OUT/$ARM/cs_files" "$KEEP/$ARM"; done
counts_file() { echo "$OUT/$1/counts/task_$NR.tsv"; }
done_gene() { [ -f "$(counts_file "$1")" ] && grep -q "^$2	" "$(counts_file "$1")"; }

echo "== inputs"
module purge
set +u; source /home1/crui/anaconda3/etc/profile.d/conda.sh; conda activate scfm_new; set -u
start=$(( 1 + PER * (NR - 1) )); stop=$(( start + PER - 1 ))
IDS=(); IDXS=()
for IDX in $(seq $start $stop); do
    ID=$(sed -n "$(( IDX + 1 ))p" "$GENES" | cut -f1)      # +1: header line
    [ -z "$ID" ] && continue
    todo=0; for ARM in $ARMS; do done_gene "$ARM" "$ID" || todo=1; done
    [ $todo -eq 0 ] && { echo "Skip $ID (counts exist)"; continue; }
    for ARM in stored recomputed; do rm -rf "${DATA:?}/$ARM/${ID:?}"; done
    python "$EXP/scripts/make_perm_inputs_geno.py" "$ID" $(( SEED_BASE + IDX )) "$DATA" || { echo "ERR perm $ID"; continue; }
    IDS+=("$ID"); IDXS+=("$IDX")
done
echo "Array task $NR: ${IDS[*]:-none}"

echo "== scFM"
for ID in "${IDS[@]}"; do
    for ARM in $ARMS; do
        done_gene "$ARM" "$ID" && continue
        t0=$SECONDS
        SCFM_GENO_ROOT=$DATA/$ARM python "$RD/experiments/prior_shrink_pilot/scripts/run_scfm_shrink.py" "$ID" "$DATA/results/$ARM/scfm" --shrink 0 --pcf none | tail -2 || echo "ERR scfm $ARM $ID"
        echo "$ID $ARM wall: scfm=$(( SECONDS - t0 ))s"
    done
done
conda deactivate

echo "== R methods"
module purge
module load gcc/13.3.0
module load r/4.4.2
for i in "${!IDS[@]}"; do
    ID=${IDS[$i]}; IDX=${IDXS[$i]}
    for ARM in $ARMS; do
        done_gene "$ARM" "$ID" && continue
        t0=$SECONDS
        Rscript "$RD/01_run_methods/scripts/run_case_real.r" "$ID" "$DATA/results/$ARM/case" "$IDX" "$DATA/$ARM" || echo "ERR case $ARM $ID"
        t1=$SECONDS
        ( cd "$DATA/$ARM/$ID" && Rscript "$LEG/run_mvSuSiE_on_real_data.r" "$ID" perm > "$ID.mvsusie.perm.log" 2>&1 ) || echo "ERR mvsusie $ARM $ID"
        t2=$SECONDS
        ( cd "$DATA/$ARM/$ID" && Rscript "$LEG/run_susie_celltype_cs.R" "$ID" > "$ID.susie.celltype.perm.log" 2>&1 ) || echo "ERR susie $ARM $ID"
        echo "$ID $ARM wall: case=$(( t1 - t0 ))s mvsusie=$(( t2 - t1 ))s susie=$(( SECONDS - t2 ))s"
    done
done

echo "== counts"
module purge
set +u; conda activate scfm_new; set -u
for ID in "${IDS[@]}"; do
    for ARM in $ARMS; do
        done_gene "$ARM" "$ID" && continue
        CF=$(counts_file "$ARM")
        [ -f "$CF" ] || python "$EXP/scripts/count_perm_sets.py" --header > "$CF"
        row=$(python "$EXP/scripts/count_perm_sets.py" "$ID" "$ARM" "$DATA") || { echo "ERR counts $ARM $ID"; continue; }
        echo "$row" | tee -a "$CF"
        cp "$DATA/results/$ARM/case/$ID.case.meta.tsv" "$DATA/results/$ARM/case/$ID.case.res.cs.pip.tsv" \
           "$DATA/results/$ARM/case/$ID.case.cs_ct.tsv" "$DATA/results/$ARM/scfm/s0/$ID.check_null.cs.tsv" \
           "$DATA/$ARM/$ID/$ID.mvsusie.perm.res.cs.pip.r.tsv" "$DATA/$ARM/$ID/$ID.susie.cs_ct.tsv" \
           "$DATA/stored/$ID/$ID.perm_index.txt" "$KEEP/$ARM/" 2>/dev/null
    done
done
for ARM in $ARMS; do
    [ -n "$(ls -A "$KEEP/$ARM")" ] && tar -czf "$OUT/$ARM/cs_files/task_$NR.${SLURM_JOB_ID:-local}.tar.gz" -C "$KEEP/$ARM" .
done

# Scratch cleanup: this task's genes only.
for ID in "${IDS[@]}"; do
    for ARM in stored recomputed; do
        rm -rf "${DATA:?}/$ARM/${ID:?}"
        rm -f "$DATA/results/$ARM/case/$ID".case.* "$DATA/results/$ARM/scfm/s0/$ID".*
    done
done
rm -rf "${KEEP:?}"
echo "Array task $NR done"
