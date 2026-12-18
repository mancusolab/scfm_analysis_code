"""Per-CT marginal eQTL p-values for case studies.

For each gene, fits Y_ct ~ X_snp + intercept marginally for every (CT, SNP) pair
on the residualized inputs and emits a long TSV.

Inputs (per gene):
  <GENO>/<gene>/<gene>.geno.resid.tsv     n × p   (residualized genotype)
  <GENO>/<gene>/<gene>.pheno.resid.m.tsv  n × k   (residualized expression per CT)
  <GENO>/<gene>/<gene>.cell_types.txt              (CT order matching the cols of pheno.resid.m)
  <GENO>/<gene>/<gene>.scfm.pip.all.tsv   for SNPIndex → SNPID mapping

Output: real_data/07_case_studies/output/<case>_<sym>_marginal.tsv
  cols: gene, cell_type, snp_idx, snp_id, chrom, pos, beta, se, t, neglog10p
where <case> defaults to "case1".
"""

import os
import sys
import argparse
import numpy as np
import pandas as pd
from scipy import stats

GENO    = "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype"
OUT_DIR = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/07_case_studies/output"


def vectorized_lm(X, y):
    """Marginal lm(y ~ X[:, j] + intercept) for every column j of X.

    Returns beta, se, t, p as length-p vectors. X is (n, p), y is (n,).
    Both pre-residualized so intercept ≈ 0; we still include intercept by
    centering both inputs first.
    """
    X = X - X.mean(axis=0, keepdims=True)
    y = y - y.mean()
    n = len(y)
    XtX = (X * X).sum(axis=0)
    XtY = X.T @ y
    beta = XtY / XtX
    # SS residual per column j: sum (y - X_j * beta_j)^2
    yty = (y * y).sum()
    ss_res = yty - 2.0 * beta * XtY + beta * beta * XtX
    sigma2 = ss_res / (n - 2)
    se = np.sqrt(sigma2 / XtX)
    t = beta / se
    p = 2.0 * stats.t.sf(np.abs(t), df=n - 2)
    return beta, se, t, p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sym", required=True)
    ap.add_argument("--gene", required=True)
    ap.add_argument("--case", default="case1", help="case prefix for output (default: case1)")
    ap.add_argument("--out-dir", default=OUT_DIR, help="output directory (default: 07_case_studies/output)")
    ap.add_argument("--geno-root", default=GENO,
                    help="per-gene input tree (default: legacy genotype directory)")
    args = ap.parse_args()

    sym, g, case = args.sym, args.gene, args.case

    geno_f  = f"{args.geno_root}/{g}/{g}.geno.resid.tsv"
    pheno_f = f"{args.geno_root}/{g}/{g}.pheno.resid.m.tsv"
    ct_f    = f"{args.geno_root}/{g}/{g}.cell_types.txt"
    snpid_f = f"{GENO}/{g}/{g}.scfm.pip.all.tsv"

    cts = open(ct_f).read().split()
    print(f"[{sym}] CTs: {cts}")

    X = pd.read_csv(geno_f, sep="\t", header=None).to_numpy(dtype=np.float64)
    Y = pd.read_csv(pheno_f, sep="\t", header=None).to_numpy(dtype=np.float64)
    snpid = pd.read_csv(snpid_f, sep="\t")
    print(f"[{sym}] X={X.shape}  Y={Y.shape}  SNPs in pip-all={len(snpid)}")
    assert X.shape[1] == len(snpid), "geno SNPs must match pip-all SNPs"
    assert Y.shape[1] == len(cts), "pheno cols must match cell_types.txt"

    sp = snpid["SNPID"].str.split("_", expand=True)
    chrom = sp[0].str.replace("chr", "", regex=False).astype(str).values
    pos   = pd.to_numeric(sp[1], errors="coerce").astype(np.int64).values

    rows = []
    for j, ct in enumerate(cts):
        b, s, t, p = vectorized_lm(X, Y[:, j])
        n10p = -np.log10(np.clip(p, 1e-300, 1.0))
        rows.append(pd.DataFrame({
            "gene": g,
            "cell_type": ct,
            "snp_idx": snpid["SNPIndex"].values,
            "snp_id":  snpid["SNPID"].values,
            "chrom":   chrom,
            "pos":     pos,
            "beta":    b,
            "se":      s,
            "t":       t,
            "neglog10p": n10p,
        }))
        print(f"  [{ct:6s}] max -log10p = {n10p.max():.2f}  at "
              f"{snpid['SNPID'].iloc[int(np.argmax(n10p))]}")

    long = pd.concat(rows, ignore_index=True)
    os.makedirs(args.out_dir, exist_ok=True)
    out = f"{args.out_dir}/{case}_{sym.lower()}_marginal.tsv"
    long.to_csv(out, sep="\t", index=False)
    print(f"[{sym}] wrote {out}  ({len(long):,} rows)")


if __name__ == "__main__":
    main()
