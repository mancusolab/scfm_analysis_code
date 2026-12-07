"""Corrected fine-mapping inputs for one gene (docs/real_data_resid_fix_pilot.md).

Rebuilds <ID>.pheno.resid.m.tsv from the raw <ID>.pheno.tsv, regressing column
j on PC1-7_QTL + sex + age of the gene's OWN j-th cell type. The stored file
used the j-th cell type of the fixed nine-type list (legacy residualize_ge.py).
Genotype residuals, .bim and cell_types.txt are symlinked unchanged.

Same residualisation code as experiments/perm_null/scripts/make_perm_inputs_geno.py
(its `recomputed` arm), without the genotype permutation.

Output: <root>/<ID>/{<ID>.pheno.resid.m.tsv, <ID>.geno.resid.tsv -> , <ID>.bim -> ,
        <ID>.cell_types.txt -> , <ID>.resid_check.tsv}
resid_check.tsv, one row per cell type: covariates the stored file used,
max|stored - legacy rule| (must be ~0: the code reproduces the stored file) and
correlation between the stored and corrected column.
Usage: python make_corrected_inputs.py <ID> <root>
"""
import os
import sys

import numpy as np
import pandas as pd

LEG = "/project2/nmancuso_8/users/crui/scfm_analysis/real_data"
SAMPLE = "/project2/nmancuso_8/users/crui/sc_susie/real_data/sample.txt"
FIXED_CTS = ["BIN", "BMem", "DC", "MonoC", "MonoNC", "NK", "Plasma", "T4", "T8"]
PHENO_COVS = [f"PC{i}_QTL" for i in range(1, 8)] + ["sex", "age"]

ID, root = sys.argv[1], sys.argv[2]
gdir = f"{LEG}/genotype/{ID}"
order_iid = pd.read_csv(SAMPLE, sep=" ", header=None)[1].tolist()
_cov = {}


def covar(ct):
    if ct not in _cov:
        df = pd.read_csv(f"{LEG}/covar/covar_{ct}_new.tsv", sep="\t").set_index("IID")
        _cov[ct] = df.loc[order_iid, PHENO_COVS].to_numpy(dtype=float)
    return _cov[ct]


def resid(y, C):
    D = np.column_stack([np.ones(len(C)), C])
    return y - D @ np.linalg.lstsq(D, y, rcond=None)[0]


Y = pd.read_csv(f"{gdir}/{ID}.pheno.tsv", sep="\t", header=None).to_numpy(dtype=float)
stored = pd.read_csv(f"{gdir}/{ID}.pheno.resid.m.tsv", sep="\t", header=None).to_numpy(dtype=float)
cts = open(f"{gdir}/{ID}.cell_types.txt").read().split()
assert Y.shape == stored.shape and Y.shape[1] == len(cts) and Y.shape[0] == len(order_iid)

legacy = np.column_stack([resid(Y[:, j], covar(FIXED_CTS[j])) for j in range(len(cts))])
own = np.column_stack([resid(Y[:, j], covar(ct)) for j, ct in enumerate(cts)])
d_legacy = np.abs(legacy - stored).max(0)
assert d_legacy.max() < 1e-8, f"{ID}: cannot reproduce the stored residuals ({d_legacy.max():.2e})"

out = f"{root}/{ID}"
os.makedirs(out, exist_ok=True)
pd.DataFrame(own).to_csv(f"{out}/{ID}.pheno.resid.m.tsv", sep="\t", index=False, header=False)
for suf in (".geno.resid.tsv", ".bim", ".cell_types.txt"):
    dst = f"{out}/{ID}{suf}"
    if not os.path.lexists(dst):
        os.symlink(f"{gdir}/{ID}{suf}", dst)
chk = pd.DataFrame({
    "gene": ID, "cell_type": cts, "stored_covariates_of": FIXED_CTS[:len(cts)],
    "shifted": [FIXED_CTS[j] != ct for j, ct in enumerate(cts)],
    "max_abs_stored_minus_legacy_rule": d_legacy,
    "cor_stored_corrected": [np.corrcoef(stored[:, j], own[:, j])[0, 1] for j in range(len(cts))],
    "var_ratio_corrected_over_stored": own.var(0) / stored.var(0)})
chk.to_csv(f"{out}/{ID}.resid_check.tsv", sep="\t", index=False)
print(f"[{ID}] k={len(cts)} shifted={int(chk.shifted.sum())} "
      f"min cor(stored, corrected)={chk.cor_stored_corrected.min():.3f}")
