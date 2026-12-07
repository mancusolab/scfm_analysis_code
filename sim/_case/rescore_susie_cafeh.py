#! /usr/bin/env python
"""
Locked scoring for SuSiE and CAFEH on any simulation replicate
(docs/MASTER.md §9.1 decision block 2026-09-28).

The sim drivers persist, per causal SNP, SuSiE's factorial joint PIP over the
k per-cell-type fits and CAFEH's joint over the summary_table per-cell-type
PIPs, and score SuSiE's credible-set size as union / n_ct. This script re-runs
the same two calls on the persisted X/Y and writes the locked quantities:

  <outdir>/<prefix>.pip_defs.tsv              one row per causal SNP
      susie_max     max_c pip_c                      (locked SuSiE PIP)
      cafeh_native  CAFEH's own get_pip()            (locked CAFEH PIP)
      susie_joint, cafeh_joint   recomputed previous definitions; they must
                                 reproduce susie_saved / cafeh_saved
      cafeh_max     recorded for reference
  <outdir>/<prefix>.susie_cs_size_signal.tsv  one row per SuSiE signal
      size_union    distinct SNPs in the union of the signal's sets
                                                     (locked SuSiE CS size)

Signals: pool the per-cell-type credible sets; two sets belong to one signal
if they share a SNP or their lead SNPs have |r| >= 0.5 (transitive). The same
rule is applied to CASE in sim/_case/case_locked_scoring.R.

Works for every sim family: the meta columns are whatever precedes SNP_index
in <prefix>.pip.tsv, and the number of effects is read from that table
(L_infer, else L_true, else L). `--data-prefix` names the X/Y files when they
differ from the metric prefix (overspec_L). Nothing in the sim data directory
is modified.
"""

import argparse as ap
import sys

import numpy as np
import pandas as pd

import jax
import jax.numpy as jnp

from cafeh.cafeh_genotype import fit_cafeh_genotype
from scfm.infer import finemap

jax.config.update("jax_enable_x64", True)
jax.config.update("jax_default_matmul_precision", "highest")

LEAD_CORR = 0.5


def joint(pip_ct):
    return -np.expm1(np.sum(np.log1p(-np.clip(pip_ct, 0.0, 1 - 1e-12)), axis=1))


def group_signals(sets, leads, Xs):
    n = len(sets)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    lead_x = Xs[:, leads]
    corr = np.abs(lead_x.T @ lead_x) / (Xs.shape[0] - 1)
    as_sets = [set(int(v) for v in s) for s in sets]
    for i in range(n):
        for j in range(i + 1, n):
            if corr[i, j] >= LEAD_CORR or as_sets[i] & as_sets[j]:
                parent[find(i)] = find(j)
    groups = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(i)
    return list(groups.values())


def main(args):
    argp = ap.ArgumentParser(description="Locked SuSiE / CAFEH scoring")
    argp.add_argument("prefix", type=str, help="metric prefix: <prefix>.pip.tsv")
    argp.add_argument("outdir", type=str)
    argp.add_argument("--data-prefix", type=str, default=None,
                      help="X/Y prefix if different from the metric prefix")
    args = argp.parse_args(args)
    data_prefix = args.data_prefix or args.prefix

    X = np.loadtxt(f"{data_prefix}.X.sim.tsv", delimiter="\t")
    Y = np.loadtxt(f"{data_prefix}.Y.sim.tsv", delimiter="\t")
    causal = pd.read_csv(f"{args.prefix}.pip.tsv", sep="\t")
    cols = list(causal.columns)
    meta_cols = cols[:cols.index("SNP_index")]
    keep = meta_cols + ["SNP_index"] + (["causal_type"] if "causal_type" in cols else [])

    for name in ("L_infer", "L_true", "L"):
        if name in cols:
            n_effects = int(causal[name].iloc[0])
            break
    else:
        sys.exit("no L column in pip.tsv")

    M = X.shape[1]
    k = Y.shape[1]
    sd = X.std(axis=0, ddof=1)
    sd[sd == 0] = 1.0
    Xs = (X - X.mean(axis=0)) / sd

    # ---- SuSiE, one fit per cell type (finemap defaults, as in the drivers) ----
    X_j = jnp.asarray(X)
    susie_ct = np.zeros((M, k))
    sets, leads, cts = [], [], []
    for idx in range(k):
        res = finemap(jnp.asarray(Y[:, idx])[:, jnp.newaxis], X_j, n_effects)
        pip_k = np.clip(np.asarray(res.pip_all), 0.0, 1.0)
        susie_ct[:, idx] = pip_k
        cs = res.cs
        if cs.empty:
            continue
        for _, g in cs.groupby("CSIndex"):
            snp = g["SNPIndex"].to_numpy().astype(int)
            sets.append(snp)
            leads.append(int(snp[np.argmax(pip_k[snp])]))
            cts.append(idx + 1)

    # ---- CAFEH, one joint fit ----
    cafeh = fit_cafeh_genotype(X.T, Y.T, K=n_effects)
    cafeh_ct = np.clip(np.asarray(cafeh.get_study_pip()).T, 0.0, 1.0)
    cafeh_native = np.clip(np.asarray(cafeh.get_pip()), 0.0, 1.0)

    defs = pd.DataFrame({
        "SNP_index": np.arange(M, dtype=int),
        "susie_joint": joint(susie_ct),
        "susie_max": susie_ct.max(axis=1),
        "cafeh_joint": joint(cafeh_ct),
        "cafeh_max": cafeh_ct.max(axis=1),
        "cafeh_native": cafeh_native,
    })
    out = causal[keep + ["susie", "cafeh"]].rename(
        columns={"susie": "susie_saved", "cafeh": "cafeh_saved"})
    out = out.merge(defs, on="SNP_index", how="left")
    out.to_csv(f"{args.outdir}/{args.prefix}.pip_defs.tsv", sep="\t",
               index=False, float_format="%.6g")

    # ---- SuSiE credible-set size per signal ----
    rows = []
    if sets:
        mean_set = float(np.mean([len(s) for s in sets]))
        for sid, members in enumerate(group_signals(sets, leads, Xs), start=1):
            union = set()
            for m in members:
                union.update(int(v) for v in sets[m])
            rows.append({"method": "susie", "signal_id": sid,
                         "size_union": len(union), "n_sets": len(members),
                         "n_cell_types": len({cts[m] for m in members}),
                         "mean_set_size": mean_set})
    size = pd.DataFrame(rows, columns=["method", "signal_id", "size_union", "n_sets",
                                       "n_cell_types", "mean_set_size"])
    for col in reversed(meta_cols):
        size.insert(0, col, causal[col].iloc[0])
    size.to_csv(f"{args.outdir}/{args.prefix}.susie_cs_size_signal.tsv", sep="\t",
                index=False)

    d_susie = float(np.abs(out["susie_joint"] - out["susie_saved"]).max())
    d_cafeh = float(np.abs(out["cafeh_joint"] - out["cafeh_saved"]).max())
    print(f"Done rescore: {args.prefix} M={M} k={k} L={n_effects} "
          f"diff_susie_joint_vs_saved={d_susie:.4f} diff_cafeh_joint_vs_saved={d_cafeh:.4f} "
          f"n_susie_signals={len(rows)}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
