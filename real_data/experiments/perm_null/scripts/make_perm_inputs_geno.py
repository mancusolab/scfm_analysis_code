"""Genotype-shuffled permutation-null inputs for one gene (docs/real_data_perm_null.md).

Shuffle donors on the GENOTYPE and keep the
covariates fixed, then regress the covariates out again (the 2026-09-30
make_perm_inputs.py permuted rows of the already-residualised expression).

Builds, in the layout every real-data driver expects:
  <root>/stored/<ID>/      <ID>.geno.resid.tsv   raw standardised genotype with its DONOR ROWS
                                                 permuted, then regressed on the unpermuted
                                                 PC1-5_genotype + sex + age (residualize_geno.py)
                           <ID>.pheno.resid.m.tsv, .bim, .cell_types.txt   symlinks to canonical
                           <ID>.perm_index.txt   seed + the row order used
  <root>/recomputed/<ID>/  same permuted genotype (symlink); <ID>.pheno.resid.m.tsv rebuilt from
                           the raw <ID>.pheno.tsv, column j regressed on PC1-7_QTL + sex + age of
                           the gene's OWN j-th cell type. The canonical file used the j-th cell
                           type of the fixed nine-type list (residualize_ge.py; MASTER section 8).
Expression and covariates stay with the donor, so the permuted genotype is independent of both
and any credible set a method reports on these inputs is a false positive.

--check: no permutation, nothing written. Verifies that this code reproduces the canonical
geno.resid.tsv, and the canonical pheno.resid.m.tsv under the legacy column indexing.
Usage: python make_perm_inputs_geno.py <ID> <seed> <root> [--check]
"""
import os
import sys

import numpy as np
import pandas as pd

LEG = "/project2/nmancuso_8/users/crui/scfm_analysis/real_data"
SAMPLE = "/project2/nmancuso_8/users/crui/sc_susie/real_data/sample.txt"
FIXED_CTS = ["BIN", "BMem", "DC", "MonoC", "MonoNC", "NK", "Plasma", "T4", "T8"]

ID, seed, root = sys.argv[1], int(sys.argv[2]), sys.argv[3]
check = "--check" in sys.argv[4:]
gdir = f"{LEG}/genotype/{ID}"
order_iid = pd.read_csv(SAMPLE, sep=" ", header=None)[1].tolist()


def covar(ct, cols):
    df = pd.read_csv(f"{LEG}/covar/covar_{ct}_new.tsv", sep="\t").set_index("IID")
    return df.loc[order_iid, cols].to_numpy(dtype=float)


def resid(Y, C):
    D = np.column_stack([np.ones(len(C)), C])
    return Y - D @ np.linalg.lstsq(D, Y, rcond=None)[0]


def read(suffix):
    return pd.read_csv(f"{gdir}/{ID}{suffix}", sep="\t", header=None).to_numpy(dtype=float)


GENO_COVS = [f"PC{i}_genotype" for i in range(1, 6)] + ["sex", "age"]
PHENO_COVS = [f"PC{i}_QTL" for i in range(1, 8)] + ["sex", "age"]
G = read(".geno.tsv")
Y = read(".pheno.tsv")
cts = open(f"{gdir}/{ID}.cell_types.txt").read().split()
C_geno = covar("BIN", GENO_COVS)          # identical in every cell-type file
assert G.shape[0] == Y.shape[0] == len(order_iid) and Y.shape[1] == len(cts)


def pheno_resid(ct_of_column):
    return np.column_stack([resid(Y[:, j], covar(ct, PHENO_COVS)) for j, ct in enumerate(ct_of_column)])


if check:
    d_geno = np.abs(resid(G, C_geno) - read(".geno.resid.tsv")).max()
    d_legacy = np.abs(pheno_resid(FIXED_CTS[:len(cts)]) - read(".pheno.resid.m.tsv")).max()
    d_own = np.abs(pheno_resid(cts) - read(".pheno.resid.m.tsv")).max()
    print(f"[{ID}] k={len(cts)} ({','.join(cts)}) M={G.shape[1]}  max|diff| vs canonical: "
          f"geno.resid {d_geno:.2e}; pheno.resid.m legacy-index {d_legacy:.2e}, own-cell-type {d_own:.2e}")
    sys.exit(0 if d_geno < 1e-10 and d_legacy < 1e-10 else 1)

order = np.random.default_rng(seed).permutation(G.shape[0])
for arm in ("stored", "recomputed"):
    os.makedirs(f"{root}/{arm}/{ID}", exist_ok=True)


def link(src, arm, suffix):
    dst = f"{root}/{arm}/{ID}/{ID}{suffix}"
    if not os.path.lexists(dst):
        os.symlink(src, dst)


geno_out = f"{root}/stored/{ID}/{ID}.geno.resid.tsv"
pd.DataFrame(resid(G[order], C_geno)).to_csv(geno_out, sep="\t", index=False, header=False)
link(geno_out, "recomputed", ".geno.resid.tsv")
link(f"{gdir}/{ID}.pheno.resid.m.tsv", "stored", ".pheno.resid.m.tsv")
pd.DataFrame(pheno_resid(cts)).to_csv(f"{root}/recomputed/{ID}/{ID}.pheno.resid.m.tsv",
                                      sep="\t", index=False, header=False)
for arm in ("stored", "recomputed"):
    for suf in (".bim", ".cell_types.txt"):
        link(f"{gdir}/{ID}{suf}", arm, suf)
with open(f"{root}/stored/{ID}/{ID}.perm_index.txt", "w") as fh:
    fh.write(f"seed\t{seed}\n" + "\n".join(map(str, order)) + "\n")
print(f"[{ID}] permuted {len(order)} genotype donor rows (seed {seed}); "
      f"fixed points: {int((order == np.arange(len(order))).sum())}; k={len(cts)} M={G.shape[1]}")
