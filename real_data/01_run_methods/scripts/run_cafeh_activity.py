"""CAFEH on one OneK1K gene with the per-cell-type activity saved
(2026-10-06, user request: CAFEH as a fifth, exploratory series of the
effects-per-cell-type panel; CAFEH stays dropped from the manuscript's real-data
analysis, MASTER section 1).

Same fit as the legacy run_cafeh.py / run_cafeh_rerun_2026_04.sh (K = 10,
90% credible sets, purity > 0.5) — the fit has no random step, so the sets
should reproduce <ID>.cafeh.rerun_2026_04.res.cs.pip.tsv; the meta file records
whether they do. New: CAFEH's activity matrix, model.active[t, k] = posterior
probability that component k is active in cell type t. CAFEH's own convention
(summary_table, min_p_active = 0.5) calls a (cell type, component) pair active
when that probability exceeds 0.5.

Outputs in <out_dir>:
  <ID>.cafeh.cs.tsv      gene, CSIndex, SNPIndex, pip, purity        (purity-pass components)
  <ID>.cafeh.cs_ct.tsv   gene, CSIndex, cell_type, p_active, active  (same components x cell types)
  <ID>.cafeh.active.tsv  component, in_cs, purity, <one p_active column per cell type>  (all K)
  <ID>.cafeh.meta.tsv    gene, N, M, k, n_cs, n_cs_ct_active, n_cs_stored, components_match_stored,
                         sets_match_stored   (exact membership can differ by ties among equal-PIP
                         variants at the 90% boundary; components and PIPs agree to ~1e-15)
Usage: python run_cafeh_activity.py <ID> <out_dir> [geno_dir]
"""
import os
import sys

import numpy as np
import pandas as pd
from cafeh.cafeh_genotype import fit_cafeh_genotype

ID, out_dir = sys.argv[1], sys.argv[2]
geno_dir = sys.argv[3] if len(sys.argv) > 3 else "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype"
K, COVERAGE, PURITY, P_ACTIVE = 10, 0.90, 0.5, 0.5
gdir = f"{geno_dir}/{ID}"

X = pd.read_csv(f"{gdir}/{ID}.geno.resid.tsv", sep="\t", header=None).to_numpy(dtype="float64")
Y = pd.read_csv(f"{gdir}/{ID}.pheno.resid.m.tsv", sep="\t", header=None).to_numpy(dtype="float64")
cts = open(f"{gdir}/{ID}.cell_types.txt").read().split()
assert Y.shape[1] == len(cts), f"{ID}: Y has {Y.shape[1]} columns, cell_types.txt lists {len(cts)}"

model = fit_cafeh_genotype(X.T, Y.T, K=K)
sets = model.get_credible_sets(COVERAGE)
purity = model.get_purity(COVERAGE)
active = np.asarray(model.active)                       # T x K
keep = [k for k in range(K) if purity[k] > PURITY]

os.makedirs(out_dir, exist_ok=True)
pip = np.asarray(model.get_pip())
cs_rows = [{"gene": ID, "CSIndex": k, "SNPIndex": int(s), "pip": pip[int(s)], "purity": purity[k]}
           for k in keep for s in sets[k]]
pd.DataFrame(cs_rows, columns=["gene", "CSIndex", "SNPIndex", "pip", "purity"]).to_csv(
    f"{out_dir}/{ID}.cafeh.cs.tsv", sep="\t", index=False)
ct_rows = [{"gene": ID, "CSIndex": k, "cell_type": ct, "p_active": active[t, k],
            "active": int(active[t, k] > P_ACTIVE)} for k in keep for t, ct in enumerate(cts)]
pd.DataFrame(ct_rows, columns=["gene", "CSIndex", "cell_type", "p_active", "active"]).to_csv(
    f"{out_dir}/{ID}.cafeh.cs_ct.tsv", sep="\t", index=False)
act = pd.DataFrame(active.T, columns=cts)
act.insert(0, "purity", [purity[k] for k in range(K)])
act.insert(0, "in_cs", [int(k in keep) for k in range(K)])
act.insert(0, "component", range(K))
act.to_csv(f"{out_dir}/{ID}.cafeh.active.tsv", sep="\t", index=False)

# Regression check against the stored 2026-04 sets (same fit, no randomness).
stored = f"{gdir}/{ID}.cafeh.rerun_2026_04.res.cs.pip.tsv"
n_stored, comp_match, match = "NA", "NA", "NA"
if os.path.exists(stored):
    old = set()
    if os.path.getsize(stored) > 0:
        df = pd.read_csv(stored, sep="\t", header=None, names=["gene", "CSIndex", "SNPIndex", "pip"])
        df = df.dropna(subset=["CSIndex", "SNPIndex"])        # some legacy files carry blank index rows
        old = {(int(float(a)), int(float(b))) for a, b in zip(df["CSIndex"], df["SNPIndex"])}
    new = {(r["CSIndex"], r["SNPIndex"]) for r in cs_rows}
    n_stored = len({c for c, _ in old})
    comp_match = int({c for c, _ in old} == set(keep))
    match = int(old == new)
n_ct = sum(r["active"] for r in ct_rows)
pd.DataFrame([{"gene": ID, "N": X.shape[0], "M": X.shape[1], "k": len(cts), "n_cs": len(keep),
               "n_cs_ct_active": n_ct, "n_cs_stored": n_stored, "components_match_stored": comp_match,
               "sets_match_stored": match}]).to_csv(
    f"{out_dir}/{ID}.cafeh.meta.tsv", sep="\t", index=False)
print(f"[{ID}] N={X.shape[0]} M={X.shape[1]} k={len(cts)} CAFEH: {len(keep)} sets, "
      f"{n_ct} (set, active cell type) pairs; stored sets {n_stored}, components_match={comp_match}, sets_match={match}")
