#! /usr/bin/env python
"""
Credible-set size per signal for the per-cell-type methods, SuSiE and CASE
(PREVIEW, docs/sim_case_rerun.md; definition chosen 2026-09-27).

SuSiE and CASE return credible sets per cell type. The original metric took
the union of sets sharing an index within their cell type and divided it by
the number of cell types, which falls below one variant when the same variant
is found in many cell types, and relies on an index that is not aligned across
cell types.

Definition used here ("union per signal"):
  1. Pool every per-cell-type credible set of the method.
  2. Two sets belong to the same signal if they share a variant, or if their
     lead variants (highest PIP within the set, in that cell type) have
     |genotype correlation| >= 0.5. Signals are the connected components.
  3. Size of a signal = number of distinct variants in the union of its sets.
Also reported, as a check: the mean size of the individual per-cell-type sets.

Since 2026-09-30 each signal also carries has_causal (1 if any of its sets
contains a simulated causal variant, else 0). Figures 2 and 3 score the
credible-set FDR of SuSiE and CASE from it, per signal: false signals /
signals. This replaces the per-cell-type-set count, which counted one shared
true effect once per cell type.

SuSiE sets come from re-running the sweep's own call, finemap(Y_k, X, L) per
cell type. CASE sets are read from dump_case_cs_from_pip_mat.r.

Writes <outdir>/<prefix>.cs_size_signal.tsv, one row per (method, signal).
"""

import argparse as ap
import os
import sys

import numpy as np
import pandas as pd

import jax
import jax.numpy as jnp

from scfm.infer import finemap

jax.config.update("jax_enable_x64", True)
jax.config.update("jax_default_matmul_precision", "highest")

LEAD_CORR = 0.5


def group_signals(sets, leads, Xs):
    """sets: list of variant-index arrays; leads: lead variant per set."""
    n = len(sets)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    lead_x = Xs[:, leads]                                 # N x n, standardized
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


def score(method, cs_long, Xs, causal):
    """cs_long: DataFrame with cell_type, cs_id, SNP_index, pip."""
    rows = []
    if cs_long.empty:
        return rows
    sets, leads, cts = [], [], []
    for (ct, _), g in cs_long.groupby(["cell_type", "cs_id"]):
        sets.append(g["SNP_index"].to_numpy())
        leads.append(int(g.loc[g["pip"].idxmax(), "SNP_index"]))
        cts.append(ct)
    mean_set = float(np.mean([len(s) for s in sets]))
    for sid, members in enumerate(group_signals(sets, leads, Xs), start=1):
        union = set()
        for m in members:
            union.update(int(v) for v in sets[m])
        rows.append({
            "method": method, "signal_id": sid, "size_union": len(union),
            "n_sets": len(members),
            "n_cell_types": len({cts[m] for m in members}),
            "mean_set_size": mean_set,
            "has_causal": int(bool(union & causal)),
        })
    return rows


def main(args):
    argp = ap.ArgumentParser(description="Credible-set size per signal")
    argp.add_argument("prefix", type=str)
    argp.add_argument("L", type=int)
    argp.add_argument("outdir", type=str)
    argp.add_argument("--case-cs", nargs=2, action="append", default=[],
                      metavar=("METHOD", "PATH"),
                      help="CASE credible-set dump, e.g. --case-cs case new.tsv")
    args = argp.parse_args(args)

    X = np.loadtxt(f"{args.prefix}.X.sim.tsv", delimiter="\t")
    Y = np.loadtxt(f"{args.prefix}.Y.sim.tsv", delimiter="\t")
    truth = pd.read_csv(f"{args.prefix}.pip.tsv", sep="\t")    # one row per causal variant
    meta = truth.iloc[0]
    causal = set(truth["SNP_index"].astype(int))
    sd = X.std(axis=0, ddof=1)
    sd[sd == 0] = 1.0
    Xs = (X - X.mean(axis=0)) / sd

    # ---- SuSiE per cell type ----
    X_j = jnp.asarray(X)
    parts = []
    for idx in range(Y.shape[1]):
        res = finemap(jnp.asarray(Y[:, idx])[:, jnp.newaxis], X_j, args.L)
        cs = res.cs
        if cs.empty:
            continue
        pip_k = np.asarray(res.pip_all)
        snp = cs["SNPIndex"].to_numpy().astype(int)
        parts.append(pd.DataFrame({
            "cell_type": idx + 1, "cs_id": cs["CSIndex"].to_numpy(),
            "SNP_index": snp, "pip": pip_k[snp]}))
    susie_long = (pd.concat(parts, ignore_index=True) if parts else
                  pd.DataFrame(columns=["cell_type", "cs_id", "SNP_index", "pip"]))

    rows = score("susie", susie_long, Xs, causal)
    for method, path in args.case_cs:
        if os.path.isfile(path):
            rows += score(method, pd.read_csv(path, sep="\t"), Xs, causal)

    meta_cols = ["Gene", "locus", "N", "L", "k", "c", "rho_g", "rho_y", "h2g", "seed"]
    out = pd.DataFrame(rows, columns=["method", "signal_id", "size_union", "n_sets",
                                      "n_cell_types", "mean_set_size", "has_causal"])
    for col in reversed(meta_cols):
        out.insert(0, col, meta[col])
    out.to_csv(f"{args.outdir}/{args.prefix}.cs_size_signal.tsv", sep="\t", index=False)

    summ = out.groupby("method")["size_union"].agg(["size", "mean"]).round(2).to_dict("index")
    print(f"Done CS size per signal: {args.prefix.split('_')[0]} k={meta['k']} c={meta['c']} {summ}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
