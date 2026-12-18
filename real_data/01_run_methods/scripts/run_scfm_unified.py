"""scFM on one OneK1K gene: ONE fit, every per-gene output (2026-11-09).

Design doc: docs/real_data_stage01_unified_rerun.md. Replaces, once promoted,
  01_run_methods/output/scfm_nopcf_all/s0/   (credible sets, 2026-09-21)
  01_run_methods/output/scfm_pip_all/        (per-SNP PIP, retired pcf = 0.8)
  04_entropy/output/per_gene/                (loadings, 2026-04/05)

Fit (identical call to the 2026-09-21 run, run_scfm_shrink.py --shrink 0 --pcf none):
  finemap(Y, X, L=10, prior_covar_filter=None, check_null_threshold=0, prior_shrink=0)
  scFM from the `prior-shrink` worktree (asserted), float64.

Outputs in <out_dir>/:
  <gene>.check_null.cs.tsv
      gene_id SNPIndex alpha c_alpha CSIndex pip_all pip_cs   (SNPIndex 0-based, CSIndex 1-based)
      pip_all = pip_cs = PIP over the effects that form a credible set.
  <gene>.scfm.checknull.pip.all.tsv      one row per SNP of the cis window
      SNPIndex SNPID pip_all pip_L10
      pip_all = 1 - prod_l (1 - alpha_lj) over the effects that form a credible
                set (0 for every SNP when the gene has no credible set);
      pip_L10 = the same product over all 10 effects (carries null-effect mass;
                kept so the choice of effect set needs no rerun).
  <gene>.entropy.tsv                     long, one row per effect x cell type
      schema of 04_entropy/output/per_gene/ without the retired kept_at_0.8.
  <gene>.active_cell_types.tsv           one row per credible set
      gene CSIndex top_pip_snp top_pip k m_<CT> x 9 n_active_CT
      dominant_celltype sharing_class active_cell_types
      rule: p_i = u1_i^2 (leading eigenvector of V_l), active iff p_i >= 1/(2k).
      Header only when the gene has no credible set. Duplicate credible sets
      (L = 10 clones) are NOT removed here; aggregation deduplicates.
  <gene>.fit.tsv                         iterations, convergence, n_cs, seconds

Usage: python run_scfm_unified.py <ENSG> <out_dir>
"""
import contextlib
import io
import os
import sys
import time

import numpy as np
import pandas as pd

import jax
import jax.numpy as jnp

sys.path.insert(0, "/project2/nmancuso_8/users/crui/scfm_prior_shrink/src")
import scfm
from scfm.infer import finemap, expected_loglikelihood

assert "scfm_prior_shrink" in scfm.__file__, f"wrong scFM on the path: {scfm.__file__}"

jax.config.update("jax_enable_x64", True)
jax.config.update("jax_default_matmul_precision", "highest")

ID, OUT = sys.argv[1], sys.argv[2]
L = 10
CT_ORDER = ["T4", "T8", "NK", "Plasma", "BMem", "BIN", "MonoC", "MonoNC", "DC"]
CS_COLS = ["gene_id", "SNPIndex", "alpha", "c_alpha", "CSIndex", "pip_all", "pip_cs"]

os.makedirs(OUT, exist_ok=True)
paths = {n: f"{OUT}/{ID}.{n}" for n in
         ["check_null.cs.tsv", "scfm.checknull.pip.all.tsv", "entropy.tsv",
          "active_cell_types.tsv", "fit.tsv"]}
if all(os.path.exists(p) for p in paths.values()):
    print(f"{ID}: all outputs exist, skip")
    sys.exit(0)

# SCFM_INPUT_ROOT points the fit at another per-gene input tree with the same layout.
INPUT_ROOT = os.environ.get("SCFM_INPUT_ROOT",
                            "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype")
DATADIR = f"{INPUT_ROOT}/{ID}"
X = jnp.array(pd.read_csv(f"{DATADIR}/{ID}.geno.resid.tsv", sep="\t", header=None).to_numpy())
Y = jnp.array(pd.read_csv(f"{DATADIR}/{ID}.pheno.resid.m.tsv", sep="\t", header=None).to_numpy())
cell_types = open(f"{DATADIR}/{ID}.cell_types.txt").read().split()
snpids = [ln.split("\t")[1] for ln in open(f"{DATADIR}/{ID}.bim") if ln.strip()]
n, p = X.shape
k = Y.shape[1]
assert len(cell_types) == k, f"{ID}: cell_types ({len(cell_types)}) != k ({k})"
assert len(snpids) == p, f"{ID}: bim rows ({len(snpids)}) != SNPs ({p})"
print(f"Gene {ID}: n={n} p={p} k={k} CTs={cell_types}  scFM from {scfm.__file__}", flush=True)


def _pip(alpha):
    """1 - prod over effects of (1 - alpha); alpha is (n_effects, p)."""
    if alpha.shape[0] == 0:
        return np.zeros(alpha.shape[1])
    return -np.expm1(np.sum(np.log1p(-np.clip(alpha, 0, 1 - 1e-12)), axis=0))


t0 = time.time()
buf = io.StringIO()  # finemap prints the full prior every iteration
with contextlib.redirect_stdout(buf):
    res = finemap(Y, X, L=L, prior_covar_filter=None, check_null_threshold=0, prior_shrink=0.0)
log = buf.getvalue()
fit_seconds = round(time.time() - t0, 1)

V = np.array(res.prior.var_b)          # (L, k, k)
alpha = np.array(res.post.prob)        # (L, p)

# ---- credible sets ----
cs = res.cs
has_cs = cs is not None and len(cs) > 0
with_cs = (np.array(sorted(cs.CSIndex.astype(int).unique())) - 1) if has_cs else np.array([], dtype=int)
pip_cs_effects = _pip(alpha[with_cs])
pip_L10 = _pip(alpha)

if has_cs:
    snp = cs.SNPIndex.astype(int).to_numpy()
    pd.DataFrame({"gene_id": ID, "SNPIndex": snp,
                  "alpha": cs.alpha.astype(float).to_numpy(),
                  "c_alpha": cs.c_alpha.astype(float).to_numpy(),
                  "CSIndex": cs.CSIndex.astype(int).to_numpy(),
                  "pip_all": pip_cs_effects[snp], "pip_cs": pip_cs_effects[snp]}
                 )[CS_COLS].to_csv(paths["check_null.cs.tsv"], sep="\t", index=False)
else:
    pd.DataFrame(columns=CS_COLS).to_csv(paths["check_null.cs.tsv"], sep="\t", index=False)

# ---- per-SNP PIP, every SNP ----
pd.DataFrame({"SNPIndex": np.arange(p), "SNPID": snpids,
              "pip_all": pip_cs_effects, "pip_L10": pip_L10}
             ).to_csv(paths["scfm.checknull.pip.all.tsv"], sep="\t", index=False)

# ---- loadings (schema of 04_entropy/scripts/run_scfm_entropy.py) ----
logL_full = float(expected_loglikelihood(Y, X, res.post, res.prior))
delta_logL = []
for l in range(L):
    post_zero_l = res.post._replace(prob=res.post.prob.at[l, :].set(0.0))
    delta_logL.append(logL_full - float(expected_loglikelihood(Y, X, post_zero_l, res.prior)))

lead_snp, lead_alpha = {}, {}
if has_cs:
    c = cs.copy()
    c["alpha"] = c["alpha"].astype(float)
    for _, r in c.loc[c.groupby("CSIndex")["alpha"].idxmax()].iterrows():
        lead_snp[int(r["CSIndex"]) - 1] = snpids[int(r["SNPIndex"])]
        lead_alpha[int(r["CSIndex"]) - 1] = float(r["alpha"])


def shannon_norm(v):
    v = np.asarray(v, dtype=float)
    if v.size <= 1:
        return float("nan")
    s = v[v > 0]
    return float(-np.sum(s * np.log(s)) / np.log(v.size))


rows, memb = [], []
for l in range(L):
    cov = V[l]
    diag = np.diag(cov).astype(float)
    eigvals, eigvecs = np.linalg.eigh(cov)
    top_eigval = float(eigvals[-1])
    trace = float(np.sum(np.abs(eigvals)))
    u1 = eigvecs[:, -1]
    p_load = u1 ** 2
    if p_load.sum() > 0:
        p_load = p_load / p_load.sum()
    H_tilde = shannon_norm(p_load)
    dpos = np.clip(diag, 0, None)
    H_diag = shannon_norm(dpos / dpos.sum()) if dpos.sum() > 0 else float("nan")
    sign_cons = max(int(np.sum(u1 > 0)), int(np.sum(u1 < 0))) / k
    for i, ct in enumerate(cell_types):
        rows.append({"gene": ID, "effect": l + 1,
                     "top_pip_snp": lead_snp.get(l, ""), "top_pip": lead_alpha.get(l, float("nan")),
                     "H_tilde": H_tilde, "H_tilde_diag": H_diag, "top_eigval": top_eigval,
                     "rank1_ratio": top_eigval / trace if trace > 0 else 0.0,
                     "sign_consistency": sign_cons, "trace": trace,
                     "max_diag": float(np.max(diag)), "min_diag": float(np.min(diag)),
                     "delta_logL": delta_logL[l], "k": k, "cell_type": ct, "p_i": float(p_load[i])})
    if l in lead_snp:  # effect forms a credible set -> membership row
        active = {ct: int(p_load[i] >= 1.0 / (2.0 * k)) for i, ct in enumerate(cell_types)}
        n_act = sum(active.values())
        m = {f"m_{ct}": active.get(ct, 0) for ct in CT_ORDER}
        memb.append({"gene": ID, "CSIndex": l + 1, "top_pip_snp": lead_snp[l], "top_pip": lead_alpha[l],
                     "k": k, **m, "n_active_CT": n_act,
                     "dominant_celltype": cell_types[int(np.argmax(p_load))],
                     "sharing_class": ("none" if n_act == 0 else "CTS" if n_act == 1
                                       else "shared" if n_act >= k else "partial"),
                     "active_cell_types": ",".join(ct for ct in CT_ORDER if active.get(ct, 0))})

pd.DataFrame(rows).to_csv(paths["entropy.tsv"], sep="\t", index=False)
MEMB_COLS = (["gene", "CSIndex", "top_pip_snp", "top_pip", "k"] + [f"m_{c}" for c in CT_ORDER]
             + ["n_active_CT", "dominant_celltype", "sharing_class", "active_cell_types"])
pd.DataFrame(memb, columns=MEMB_COLS).to_csv(paths["active_cell_types.tsv"], sep="\t", index=False)

# fit.tsv is written last: its presence marks the gene as complete
pd.DataFrame([{"gene_id": ID, "n_iter": log.count("ELBO["),
               "converged": "ELBO has converged" in log, "n_cs": len(with_cs),
               "sum_pip_all": round(float(pip_cs_effects.sum()), 4),
               "sum_pip_L10": round(float(pip_L10.sum()), 4),
               "fit_seconds": fit_seconds}]).to_csv(paths["fit.tsv"], sep="\t", index=False)
print(f"  {len(with_cs)} CS, {log.count('ELBO[')} iterations, "
      f"converged={'ELBO has converged' in log}, fit {fit_seconds}s, total {time.time() - t0:.0f}s", flush=True)
