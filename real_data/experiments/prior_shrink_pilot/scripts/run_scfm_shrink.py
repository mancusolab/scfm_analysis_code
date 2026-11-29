#! /usr/bin/env python
"""scFM on one OneK1K gene with prior shrinkage (advisor feedback 2026-09-21, F4 / F5).

Same config as 01_run_methods/scripts/run_scfm_cs.py (L=10, pcf=0.8 max_diag,
check_null=0, x64) plus `prior_shrink=s` from the scFM `prior-shrink` worktree
(asserted; the pinned package is not touched). One fit per value in --shrink;
s = 0 is scFM as published and is the regression check.

As in the simulation drivers (sim/mixed_effects/fdp_forensics/sim_fit_shrink_shared.py)
the pcf filter is applied HERE, on the UNSHRUNK max diagonal, so that it means
the same at every s: finemap is called with prior_covar_filter=None and the
kept effects are those within 0.8 log10 of the first (largest) effect. The
reorder inside finemap uses the nuclear norm (= trace), which shrinkage leaves
unchanged. At s = 0 this is exactly finemap's own max_diag filter.

Output per s in <out_dir>/s<S>/ :
  <gene>.check_null.cs.tsv   header gene_id SNPIndex alpha c_alpha CSIndex pip_all pip_cs
                             (the layout the eGene / Figure 4 aggregators read;
                             header only when no credible set)
  <gene>.scfm.checknull.pip.all.tsv   per-SNP PIP over the kept effects (scfm_pip_all layout)
  <gene>.fit.tsv             one row: iterations, converged, effects kept, n CS, seconds
--pcf none (the 2026-09-21 decision: pcf retired, check_null = 0 alone) keeps all
effects; --pcf 0.8 reproduces the canonical filter.
"""

import argparse as ap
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
from scfm.infer import finemap

assert "scfm_prior_shrink" in scfm.__file__, f"wrong scFM on the path: {scfm.__file__}"

jax.config.update("jax_enable_x64", True)
jax.config.update("jax_default_matmul_precision", "highest")

PCF = None  # set from --pcf below
COLS = ["gene_id", "SNPIndex", "alpha", "c_alpha", "CSIndex", "pip_all", "pip_cs"]

argp = ap.ArgumentParser()
argp.add_argument("ID")
argp.add_argument("out_dir")
argp.add_argument("--shrink", default="0,0.25")
argp.add_argument("--pcf", default="0.8", help="max_diag prior-covariance filter, or 'none' (pcf retired 2026-09-21)")
a = argp.parse_args()
ID = a.ID
PCF = None if a.pcf.lower() == "none" else float(a.pcf)

# SCFM_GENO_ROOT: per-gene input root override (experiments/perm_null reads donor-permuted
# expression from its own tree); default = the canonical genotype directory.
DATADIR = f"{os.environ.get('SCFM_GENO_ROOT', '/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype')}/{ID}"
X = jnp.array(pd.read_csv(f"{DATADIR}/{ID}.geno.resid.tsv", sep="\t", header=None).to_numpy())
Y = jnp.array(pd.read_csv(f"{DATADIR}/{ID}.pheno.resid.m.tsv", sep="\t", header=None).to_numpy())
k = Y.shape[1]
print(f"Gene {ID}: X={X.shape}  Y={Y.shape}  scFM from {scfm.__file__}", flush=True)


def _pip(alpha):
    return -np.expm1(np.sum(np.log1p(-np.clip(alpha, 0, 1 - 1e-12)), axis=0))


for s in [float(v) for v in a.shrink.split(",")]:
    out = f"{a.out_dir}/s{s:g}"
    os.makedirs(out, exist_ok=True)
    cs_path = f"{out}/{ID}.check_null.cs.tsv"
    if os.path.exists(cs_path) and os.path.exists(f"{out}/{ID}.fit.tsv"):
        print(f"  s={s:g}: exists, skip")
        continue

    t0 = time.time()
    buf = io.StringIO()  # finemap prints the full prior every iteration
    with contextlib.redirect_stdout(buf):
        res = finemap(Y, X, L=10, prior_covar_filter=None, check_null_threshold=0, prior_shrink=s)
    log = buf.getvalue()

    V = np.array(res.prior.var_b)
    alpha = np.array(res.post.prob)
    tr = np.trace(V, axis1=1, axis2=2)
    raw_diag = (np.diagonal(V, axis1=1, axis2=2) - s * tr[:, None] / k) / (1.0 - s)
    norms = np.clip(raw_diag.max(axis=1), 1e-300, None)
    keep = (np.where((np.log10(norms[0]) - np.log10(norms)) <= PCF)[0] if PCF is not None
            else np.arange(V.shape[0]))

    cs = res.cs
    if cs is not None and len(cs):
        cs = cs[cs.CSIndex.astype(int).isin(keep + 1)].copy()
    if cs is None or len(cs) == 0:
        pd.DataFrame(columns=COLS).to_csv(cs_path, sep="\t", index=False)
        n_cs = 0
    else:
        with_cs = np.array(sorted(cs.CSIndex.astype(int).unique())) - 1
        pip_all, pip_cs = _pip(alpha[keep]), _pip(alpha[with_cs])
        snp = cs.SNPIndex.astype(int).to_numpy()
        renum = {int(l) + 1: i + 1 for i, l in enumerate(keep)}  # finemap renumbers after pcf
        pd.DataFrame({"gene_id": ID, "SNPIndex": snp, "alpha": cs.alpha.astype(float).to_numpy(),
                      "c_alpha": cs.c_alpha.astype(float).to_numpy(),
                      "CSIndex": [renum[int(c)] for c in cs.CSIndex], "pip_all": pip_all[snp],
                      "pip_cs": pip_cs[snp]})[COLS].to_csv(cs_path, sep="\t", index=False)
        n_cs = len(with_cs)
    # per-SNP PIP over the kept effects, the scfm_pip_all layout (SNPID from the legacy file)
    pip_df = pd.DataFrame({"SNPIndex": np.arange(alpha.shape[1]), "pip_all": _pip(alpha[keep])})
    snpid_src = f"{DATADIR}/{ID}.scfm.pip.all.tsv"
    if os.path.exists(snpid_src):
        pip_df = pip_df.merge(pd.read_csv(snpid_src, sep="\t")[["SNPIndex", "SNPID"]], on="SNPIndex", how="left")[["SNPIndex", "SNPID", "pip_all"]]
    pip_df.to_csv(f"{out}/{ID}.scfm.checknull.pip.all.tsv", sep="\t", index=False)

    pd.DataFrame([{"gene_id": ID, "shrink": s, "n_iter": log.count("ELBO["),
                   "converged": "ELBO has converged" in log, "effects_kept_pcf": len(keep),
                   "n_cs": n_cs, "fit_seconds": round(time.time() - t0, 1)}]
                 ).to_csv(f"{out}/{ID}.fit.tsv", sep="\t", index=False)
    print(f"  s={s:g}: {n_cs} CS, {len(keep)}/10 effects kept, {log.count('ELBO[')} iterations, "
          f"converged={'ELBO has converged' in log}, {time.time() - t0:.0f}s", flush=True)
