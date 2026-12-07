"""Stage 12 regression gate -- Stage-12 entropy copies vs canonical Stage 06.

submit_scfm_covar.sh re-runs the SAME scFM fit as Stage 06 and writes a
throwaway copy of the entropy TSV alongside the covar sidecar. This script is
the check that the re-run did not move Figure 5 panels A/B/C.

The check is NUMERIC, not byte-identity. Byte-identity is unachievable:

  * Non-CS-pass effects (top_pip is NaN) have V_l = isotropic noise
    (rank1_ratio = 1/k), so the top eigenvector of V_l is arbitrary and flips
    between runs -- p_i can differ by up to ~0.7. Those effects are dropped by
    compute_membership.py's CS-pass filter and never reach Stage 12's join, so
    they are excluded here too.

  * top_pip_snp is non-deterministic for ~36% of credible sets, which contain
    two or more perfect-LD proxies with bit-identical alpha; idxmax() breaks
    the tie arbitrarily. Excluded from the comparison. Harmless for Stage 12
    (the aggregator joins on (gene, effect); v_ij/resid_ij/bbar_i do not depend
    on which proxy is named) but it is why compute_membership.py must never be
    re-run -- its L=10 clone-dedup key includes top_pip_snp.

  * A handful of effects are CS-pass (top_pip is not NaN) yet have V_l pinned
    at the numerical floor, EXACTLY isotropic: max_diag == min_diag == 1e-20,
    trace == k * 1e-20, rank1_ratio == 1/k. An isotropic matrix is diagonalized
    by ANY orthonormal basis, so its "top eigenvector" -- and therefore p_i,
    H_tilde and sign_consistency -- is whatever LAPACK happens to return. These
    are excluded too (DEGENERATE_FLOOR below). Repo-wide this is 29 effects
    across 3 genes, of which 3 survive the clone-dedup into
    effect_celltype_membership.tsv: ENSG00000147996 (partial/T8),
    ENSG00000234665 (shared/T4), ENSG00000235999 (CTS/NK).

    Their contribution to Stage 12 is nil -- v_ij ~ 1e-20 against typical
    per-gene traces, so they cannot move any cell in Panel D. They do mean
    3 of the 3,782 effects behind Figure 5 A/B/C carry an arbitrary
    dominant_celltype / sharing_class. That is a pre-existing Stage-06
    property, not something the Stage-12 re-run introduced, and it is not
    fixable by re-running compute_membership.py (see above).

On CS-pass rows the observed agreement is ~5e-12, so TOL = 1e-9 is loose by
three orders of magnitude. Anything failing it is a real regression.

Usage:
    python check_entropy_regression.py [stage12_entropy_dir] [stage06_dir]
Exit status 0 = pass, 1 = regression.
"""

import glob
import os
import sys

import numpy as np
import pandas as pd

ROOT = "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
NEW_DIR = sys.argv[1] if len(sys.argv) > 1 else \
    f"{ROOT}/real_data/12_ct_sharing/output/per_gene_entropy_check"
REF_DIR = sys.argv[2] if len(sys.argv) > 2 else \
    f"{ROOT}/real_data/06_entropy/output/per_gene"

TOL = 1e-9
IGNORE_COLS = {"top_pip_snp"}     # see module docstring
KEY = ["effect", "cell_type"]

# V_l at the numerical floor -> exactly isotropic -> arbitrary eigenvector.
DEGENERATE_FLOOR = 1e-19


def drop_degenerate(df):
    """Drop effects whose V_l is pinned at the isotropic numerical floor."""
    if not {"max_diag", "min_diag"} <= set(df.columns):
        return df
    bad = (df.max_diag <= DEGENERATE_FLOOR) & np.isclose(df.max_diag, df.min_diag)
    return df[~bad]


def main():
    files = sorted(glob.glob(f"{NEW_DIR}/*.entropy.tsv"))
    if not files:
        sys.exit(f"No *.entropy.tsv under {NEW_DIR}")
    print(f"Comparing {len(files):,} genes")
    print(f"  new: {NEW_DIR}")
    print(f"  ref: {REF_DIR}")
    print(f"  CS-pass rows only (top_pip.notna()), tol={TOL:g}, "
          f"ignoring {sorted(IGNORE_COLS)}\n")

    worst, worst_where = 0.0, None
    fails, missing, n_cs = [], [], 0
    n_degen_genes = [0]

    for f in files:
        base = os.path.basename(f)
        ref = f"{REF_DIR}/{base}"
        if not os.path.exists(ref):
            missing.append(base)
            continue

        a = pd.read_csv(f, sep="\t")
        b = pd.read_csv(ref, sep="\t")
        if list(a.columns) != list(b.columns):
            fails.append((base, "columns", float("nan")))
            continue

        # the rows that actually reach effect_celltype_membership.tsv,
        # minus the degenerate-V_l effects whose eigenvector is arbitrary
        a = drop_degenerate(a[a.top_pip.notna()]).sort_values(KEY).reset_index(drop=True)
        b = drop_degenerate(b[b.top_pip.notna()]).sort_values(KEY).reset_index(drop=True)
        if len(a) == 0:
            n_degen_genes[0] += 1
            continue
        if a.shape != b.shape or not (a[KEY].values == b[KEY].values).all():
            fails.append((base, "cs-pass row set", float("nan")))
            continue
        n_cs += a.drop_duplicates("effect").shape[0]

        for c in a.columns:
            if c in IGNORE_COLS:
                continue
            if a[c].dtype.kind in "fi":
                x, y = a[c].to_numpy(float), b[c].to_numpy(float)
                m = np.isfinite(x) & np.isfinite(y)
                if np.isfinite(x).sum() != np.isfinite(y).sum():
                    fails.append((base, f"{c} (NaN pattern)", float("nan")))
                if not m.any():
                    continue
                d = float(np.abs(x[m] - y[m]).max())
                if d > worst:
                    worst, worst_where = d, (base, c)
                if d > TOL:
                    fails.append((base, c, d))
            else:
                if not (a[c].astype(str) == b[c].astype(str)).all():
                    fails.append((base, f"{c} (string)", float("nan")))

    print(f"CS-pass effects compared : {n_cs:,}")
    if n_degen_genes[0]:
        print(f"Genes skipped entirely   : {n_degen_genes[0]} "
              f"(every CS-pass effect has V_l at the isotropic floor)")
    print(f"max absolute difference  : {worst:.3e}"
          + (f"  at {worst_where[0]} / {worst_where[1]}" if worst_where else ""))
    if missing:
        print(f"\nNot present in Stage 06 ({len(missing)}): "
              f"{missing[:5]}{' ...' if len(missing) > 5 else ''}")
        print("  (expected 0 -- Stage 06 covers all 3,139 scFM eGenes)")

    if fails:
        print(f"\nREGRESSION -- {len(fails)} failing (gene, column):")
        for g, c, d in fails[:40]:
            print(f"  {g:<34} {c:<24} {d:.3e}" if np.isfinite(d)
                  else f"  {g:<34} {c}")
        if len(fails) > 40:
            print(f"  ... and {len(fails) - 40} more")
        return 1

    print("\nPASS -- Stage 12 re-run reproduces Stage 06 on every CS-pass row.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
