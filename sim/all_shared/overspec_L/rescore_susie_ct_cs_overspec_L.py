#!/usr/bin/env python
# Stage 2c (SuSiE) -- per-cell-type credible-set counts for overspec_L_final.
#
# The Stage 1 scorer pools per-cell-type SuSiE credible sets into a single
# n_cs_retained per gene, which loses how many cell types actually formed a
# CS. Panel 5 of the overspec_L figure needs the conditional mean
#
#     cs_per_nonempty_ct = n_cs_total / n_ct_nonempty
#
# i.e. credible sets averaged over ONLY the cell types that returned >= 1 CS.
# This script re-derives that quantity without touching Stage 1. It rebuilds
# X / Y from the same seed path the scorer uses (hf._gen_ld -> hf.sim_geno ->
# sim_pheno), so the per-cell-type SuSiE fits are bit-for-bit the Stage 1
# fits, and refits finemap on each column of Y at L_infer.
#
# Output: {prefix}.ct_cs.tsv, one row (Method = susie), meta columns as in the
# fdp files, then n_ct_nonempty, n_cs_total, cs_per_nonempty_ct (NA when no
# cell type formed a CS). n_cs_total must equal n_cs_retained in the arm's
# fdp.tsv -- the script checks and warns if not.

import argparse as ap
import os
import sys
import warnings

import numpy as np
import pandas as pd
import jax
import jax.numpy as jnp
import jax.random as rdm

import helper_function as hf
from scfm.infer import finemap

jax.config.update("jax_enable_x64", True)
jax.config.update("jax_default_matmul_precision", "highest")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sim_pheno_overspec_L_final import sim_pheno  # noqa: E402


def main(argv):
    argp = ap.ArgumentParser(description="Per-cell-type SuSiE CS counts (overspec_L)")
    argp.add_argument("IDX", type=str)
    argp.add_argument("N", type=int)
    argp.add_argument("L_sim", type=int)
    argp.add_argument("L_infer", type=int)
    argp.add_argument("k", type=int)
    argp.add_argument("c", type=int)
    argp.add_argument("rho_g", type=float)
    argp.add_argument("rho_y", type=float)
    argp.add_argument("h2g_string", type=str)
    argp.add_argument("seed", type=int)
    argp.add_argument("Line", type=int)
    argp.add_argument("sweep_tag", type=str)
    args = argp.parse_args(argv)

    IDX, N, L_sim, L_infer, k, c = args.IDX, args.N, args.L_sim, args.L_infer, args.k, args.c
    rho_g, rho_y, seed, Line, sweep_tag = args.rho_g, args.rho_y, args.seed, args.Line, args.sweep_tag
    h2g_string = args.h2g_string.strip("[]")
    h2g_array = [float(x) for x in h2g_string.split(",")]
    h2g = jnp.array(h2g_array)
    h2g_string_f = h2g_string.replace(",", "_").replace(" ", "")
    gene = IDX.split("/")[-1]

    # --- identical data path to sim_pheno_overspec_L_final.py ---------------
    key = rdm.PRNGKey(seed)
    png_key, x_key = rdm.split(key)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
    L_chol, LD, mu = hf._gen_ld(IDX)
    X = hf.sim_geno(L_chol, N, x_key)
    pheno, selector, png_key = sim_pheno(X, L_sim, k, c, rho_g, rho_y, h2g, png_key)

    stem = f"{IDX}_{N}_{L_sim}"
    tail = f"{k}_{c}_{rho_g}_{rho_y}_{h2g_string_f}_{seed}"
    prefix = f"{stem}_Li{L_infer}_{tail}.{sweep_tag}"

    # --- per-cell-type SuSiE, fit at L_infer (same call as Stage 1) ---------
    n_cs_per_ct = []
    for Y_k in (jnp.array(col)[:, jnp.newaxis] for col in zip(*pheno)):
        res = finemap(Y_k, X, L_infer)
        n_ct = 0
        if not res.cs.empty:
            for cs_idx in res.cs["CSIndex"].unique():
                if len(res.cs[res.cs["CSIndex"] == cs_idx]["SNPIndex"]) > 0:
                    n_ct += 1
        n_cs_per_ct.append(n_ct)

    n_cs_total = int(sum(n_cs_per_ct))
    n_ct_nonempty = int(sum(1 for n in n_cs_per_ct if n > 0))
    cs_per_nonempty_ct = n_cs_total / n_ct_nonempty if n_ct_nonempty > 0 else float("nan")

    # --- cross-check against the Stage 1 pooled count -----------------------
    fdp_path = f"{prefix}.fdp.tsv"
    if os.path.exists(fdp_path):
        fdp = pd.read_csv(fdp_path, sep="\t")
        pooled = int(fdp.loc[fdp["Method"] == "susie", "n_cs_retained"].iloc[0])
        if pooled != n_cs_total:
            print(f"WARNING {gene} Li={L_infer}: refit n_cs_total={n_cs_total} "
                  f"!= Stage 1 n_cs_retained={pooled}", file=sys.stderr)

    row = {
        "Method": "susie", "Gene": gene, "locus": Line, "N": N,
        "L_sim": L_sim, "L_infer": L_infer, "k": k, "c": c,
        "rho_g": rho_g, "rho_y": rho_y, "h2g": str(h2g_array), "seed": seed,
        "n_ct_nonempty": n_ct_nonempty, "n_cs_total": n_cs_total,
        "cs_per_nonempty_ct": cs_per_nonempty_ct,
    }
    pd.DataFrame([row]).to_csv(f"{prefix}.ct_cs.tsv", sep="\t", index=False, na_rep="NA")
    print(f"Done ct_cs: {gene} Li={L_infer} per_ct={n_cs_per_ct} "
          f"n_ct_nonempty={n_ct_nonempty} n_cs_total={n_cs_total} "
          f"cs_per_nonempty_ct={cs_per_nonempty_ct:.3f}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
