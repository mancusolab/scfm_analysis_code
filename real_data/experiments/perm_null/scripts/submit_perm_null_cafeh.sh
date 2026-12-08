#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=main
#SBATCH --time=1:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --array=1
#SBATCH --job-name=perm_null_cafeh
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/experiments/perm_null/geno_perm/logs/perm_null_cafeh.%A_%a.out

# CAFEH on the genotype-shuffled null (CAFEH as a fifth,
# exploratory series of the two false-positive panels; docs/real_data_perm_null.md).
# Same genes, seeds and two expression arms as submit_perm_null_geno.sh: the
# permuted inputs are regenerated from seed 18,000,000 + IDX (deterministic), CAFEH
# is fit with 01_run_methods/scripts/run_cafeh_activity.py (K = 10, 90% sets,
# purity > 0.5, activity saved), and the number of purity-passing credible sets is
# the false-set count. One counts TSV per (arm, task); the cs / cs_ct files are
# tarred per task; scratch is removed per task.
# Smoke: sbatch --partition=debug --time=0:30:00 --array=1 submit_perm_null_cafeh.sh
# Full:  sbatch --array=2-26 submit_perm_null_cafeh.sh      (PER = 50 -> 26 tasks for 1,282 genes)

set -uo pipefail
RD=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data
EXP=$RD/experiments/perm_null
GP=$EXP/geno_perm
GENES=${GENES:-$GP/genes_discordant.tsv}
PER=${PER:-50}
ARMS=${ARMS:-"stored recomputed"}
DATA=/scratch1/$USER/perm_null_cafeh
OUT=$GP/output
SEED_BASE=18000000          # MASTER section 9.7, same as the four-method run
export TMPDIR=/scratch1/$USER/tmp; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1

NR=${SLURM_ARRAY_TASK_ID:-1}
KEEP=$DATA/keep_$NR
for ARM in $ARMS; do mkdir -p "$OUT/$ARM/counts_cafeh" "$OUT/$ARM/cs_files_cafeh" "$KEEP/$ARM"; done
counts_file() { echo "$OUT/$1/counts_cafeh/task_$NR.tsv"; }
done_gene() { [ -f "$(counts_file "$1")" ] && grep -q "^$2	" "$(counts_file "$1")"; }

module purge
set +u; source /home1/crui/anaconda3/etc/profile.d/conda.sh; conda activate scfm_new; set -u
start=$(( 1 + PER * (NR - 1) )); stop=$(( start + PER - 1 ))
for IDX in $(seq $start $stop); do
    ID=$(sed -n "$(( IDX + 1 ))p" "$GENES" | cut -f1)      # +1: header line
    [ -z "$ID" ] && continue
    todo=0; for ARM in $ARMS; do done_gene "$ARM" "$ID" || todo=1; done
    [ $todo -eq 0 ] && { echo "Skip $ID (counts exist)"; continue; }
    for ARM in stored recomputed; do rm -rf "${DATA:?}/$ARM/${ID:?}"; done
    python "$EXP/scripts/make_perm_inputs_geno.py" "$ID" $(( SEED_BASE + IDX )) "$DATA" || { echo "ERR perm $ID"; continue; }
    for ARM in $ARMS; do
        done_gene "$ARM" "$ID" && continue
        CF=$(counts_file "$ARM")
        [ -f "$CF" ] || printf "gene\tarm\tn_cafeh\tn_cafeh_ct_active\n" > "$CF"
        t0=$SECONDS
        if python "$RD/01_run_methods/scripts/run_cafeh_activity.py" "$ID" "$DATA/results/$ARM" "$DATA/$ARM" > "$DATA/results/$ARM/$ID.log" 2>&1; then
            n=$(awk -F'\t' 'NR==2{print $5"\t"$6}' "$DATA/results/$ARM/$ID.cafeh.meta.tsv")
            printf "%s\t%s\t%s\n" "$ID" "$ARM" "$n" | tee -a "$CF"
            cp "$DATA/results/$ARM/$ID.cafeh.cs.tsv" "$DATA/results/$ARM/$ID.cafeh.cs_ct.tsv" "$DATA/results/$ARM/$ID.cafeh.meta.tsv" "$KEEP/$ARM/"
        else
            echo "ERR cafeh $ARM $ID"; tail -3 "$DATA/results/$ARM/$ID.log"
        fi
        echo "$ID $ARM wall: cafeh=$(( SECONDS - t0 ))s"
    done
    for ARM in stored recomputed; do rm -rf "${DATA:?}/$ARM/${ID:?}"; rm -f "$DATA/results/$ARM/$ID".*; done
done
for ARM in $ARMS; do
    [ -n "$(ls -A "$KEEP/$ARM")" ] && tar -czf "$OUT/$ARM/cs_files_cafeh/task_$NR.${SLURM_JOB_ID:-local}.tar.gz" -C "$KEEP/$ARM" .
done
rm -rf "${KEEP:?}"
echo "Array task $NR done"
