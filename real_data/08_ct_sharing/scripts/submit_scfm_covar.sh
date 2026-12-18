#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=main
#SBATCH --time=4:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --array=1-311%100
#SBATCH --job-name=scfm_covar
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/08_ct_sharing/logs/scfm_covar.%A_%a.out

# Stage 08 -- cross-cell-type sharing structure (Figure 5 panel D).
#
# Panel D is a single 9x9 matrix split by the diagonal: lower-left triangle =
# effect-sharing correlation, upper-right = residual/expression correlation.
# (Earlier drafts called these two separate panels D and E; they are merged.)
#
# Re-runs the SAME scFM fit as Stage 04 (run_scfm_entropy.py, L=10,
# prior_covar_filter=None, check_null_threshold=0) but passes a third argv so
# the extractor also dumps the full V_l off-diagonals + resid_var + bbar that
# the entropy TSV discards.
#
# Entropy output goes to a THROWAWAY dir, never to the canonical Stage-04
# per_gene/ -- Figure 5 panels A/B/C must not move. The throwaway copies are
# the regression check, but that check is NUMERIC, NOT byte-identity:
#
#   compare against real_data/04_entropy/output/per_gene/<gene>.entropy.tsv
#   restricted to CS-pass rows (top_pip.notna()), tol 1e-9, IGNORING
#   top_pip_snp.   -> scripts/check_entropy_regression.py
#
# Why byte-identity fails (measured on the 8-gene test set, 2026-08-27):
#   * CS-pass rows agree to 4.9e-12 -- pure floating-point jitter.
#   * Large p_i diffs (up to 0.67) occur ONLY on non-CS-pass effects, where
#     V_l is isotropic noise (rank1_ratio = 1/k) so its top eigenvector is
#     arbitrary and flips run to run. Those effects are dropped by the
#     CS-pass filter and never reach the Stage-08 join.
#   * top_pip_snp is non-deterministic for 1,330/3,677 (36.2%) of credible
#     sets, which contain >=2 perfect-LD proxies with bit-identical alpha;
#     idxmax() breaks the tie arbitrarily. Harmless here (the aggregator
#     joins on (gene, effect) and v_ij/resid_ij/bbar_i do not depend on which
#     proxy is named) -- but it is why compute_membership.py must NEVER be
#     re-run: its L=10 clone-dedup key includes top_pip_snp.
#
# Node exclusions: d15-31/34/35 are the broken-/home1-mount nodes recorded in
# real_data_stage11_sldsc.md. d15-27 was added 2026-08-27 after array 5611352 --
# tasks 10/11/12 landed there and sat 13+ min with ZERO bytes written to their
# .out/.err (they hang before the first echo, i.e. before conda activate can
# read /home1), while all 933 tasks that completed ran on other nodes and took
# 3-7 min each. Requeued with d15-27 excluded, they completed normally.
#
# Gene list is the scFM eGene set (3,139), NOT the 2,553 4-way consensus list
# the Stage-04 submitter used -- see memory
# feedback_scfm_characterization_uses_scfm_egenes.

module purge
source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm_new

export TMPDIR=/scratch1/$USER/tmp; mkdir -p "$TMPDIR"
export SCFM_INPUT_ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/00_preprocessing/output/inputs_corrected

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

NR=${SLURM_ARRAY_TASK_ID:-$1}

ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2
STAGE=$ROOT/real_data/08_ct_sharing
GENE_LIST=$ROOT/real_data/02_egenes/output/egenes_scfm.txt
COVAR_DIR=$STAGE/output/per_gene
ENTROPY_DIR=$STAGE/output/per_gene_entropy_check
SCRIPT=$ROOT/real_data/04_entropy/scripts/run_scfm_entropy.py
TOTAL=$(wc -l < "$GENE_LIST")

mkdir -p "$COVAR_DIR" "$ENTROPY_DIR"

# 10 genes per array task -> 311 tasks cover the 3,102 scFM eGenes
start=$(( 1 + 10 * (NR - 1) ))
stop=$(( start + 9 ))

echo "Array task $NR: genes $start..$stop  (total=$TOTAL)"

for IDX in $(seq $start $stop); do
    [ $IDX -gt $TOTAL ] && break
    ID=$(sed "${IDX}q;d" "$GENE_LIST")
    [ -z "$ID" ] && continue

    # skip-if-exists keys on the COVAR file, not the entropy file
    OUT=$COVAR_DIR/${ID}.covar.tsv
    if [ -f "$OUT" ]; then
        echo "Skip $ID (covar output exists)"
        continue
    fi

    python "$SCRIPT" "$ID" "$ENTROPY_DIR" "$COVAR_DIR" || echo "ERR $ID"
done

echo "Array task $NR done"
