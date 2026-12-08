#! /usr/bin/env python

# Cell-type-activity campaign for the L-overspecification figure -- Python leg
# (scFM CTI / per-cell-type SuSiE / CAFEH activity).
# The overspec_L supplementary figure gets a sixth panel, cell type power,
# matching the five all-shared sweeps.
#
# Forked from sim/partially_shared/celltype_membership/
# sim_pheno_celltype_membership.py, from which sim_pheno() and the ctact_lib
# activity helpers are imported unchanged. The ONE structural difference, as in
# sim_pheno_overspec_L_final.py: the generative model has L_sim causal effects
# while every method is fit at each L_infer in the arm list. One dataset per
# gene (seed is LINE-independent, 25300 + IDX, MASTER section 9.7); all arms
# are fit on that same X/Y so the comparison is paired in L_infer alone.
#
# Scoring convention is the Figure 2 one (MASTER section 9.1, 2026-06-27):
# all-shared => every cell type is causal, so only power (active / k) is
# scored downstream; this script only records which cell types each method
# calls active per arm.
#   scFM  : CTI eigenvector membership (m_i = 1 iff p_i >= 1/(2k)) pooled over
#           CS-pass effects; prior_covar_filter=None so V_l is intact.
#   SuSiE : cell type active iff its own finemap returns >= 1 CS.
#   CAFEH : purity-retained component active in cell type t iff active[t] > 0.5.
# mvSuSiE and CASE come from the R leg (run_ctact_mvsusie_case_overspec_L.r).
#
# Output: {data_prefix}.ct_activity.tsv, long, one row per arm x method x cell
# type, columns  Gene locus N L k c rho_g rho_y h2g seed Line L_infer method
# cell_type active  (L = L_sim; Line = arm index, 1-based, in list order).
# The R leg writes the SAME column order so the concat can append both.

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

CTM_DIR = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/partially_shared/celltype_membership"
sys.path.insert(0, CTM_DIR)
from sim_pheno_celltype_membership import sim_pheno          # noqa: E402
from ctact_lib import (susie_cs_activity, cafeh_cs_activity,  # noqa: E402
                       union_activity)

jax.config.update("jax_enable_x64", True)
jax.config.update("jax_default_matmul_precision", "highest")

ACT_COLS = ["Gene", "locus", "N", "L", "k", "c", "rho_g", "rho_y", "h2g",
            "seed", "Line", "L_infer", "method", "cell_type", "active"]


def scfm_cti_activity(result, L_infer, k):
    """scFM CTI active set pooled over CS-pass effects (same rule as the
    generic driver): per effect l, top eigenvector of V_l, squared loadings
    normalised to 1, member iff >= 1/(2k); effects without a CS contribute
    nothing."""
    cs_pass = set()
    if result.cs is not None and len(result.cs) > 0:
        cs_pass = set(int(x) - 1 for x in result.cs["CSIndex"].unique())
    active = np.zeros(k, dtype=int)
    p_thr = 1.0 / (2.0 * k)
    for l in range(L_infer):
        if l not in cs_pass:
            continue
        cov = np.array(result.prior.var_b[l])
        _, eigvecs = np.linalg.eigh(cov)
        p = eigvecs[:, -1] ** 2
        s = float(p.sum())
        if s > 0:
            p = p / s
        active = np.maximum(active, (p >= p_thr).astype(int))
    return active


def main(argv):
    argp = ap.ArgumentParser(description="overspec_L cell-type-activity sim, Python leg")
    argp.add_argument("IDX", type=str, help="Gene path prefix (DATADIR/ID/ID)")
    argp.add_argument("N", type=int)
    argp.add_argument("L_sim", type=int, help="TRUE number of shared effects")
    argp.add_argument("L_infer_list", type=str, help="comma-separated L_infer arms, e.g. 2,3,5,10")
    argp.add_argument("k", type=int)
    argp.add_argument("c", type=int)
    argp.add_argument("rho_g", type=float)
    argp.add_argument("rho_y", type=float)
    argp.add_argument("h2g_string", type=str)
    argp.add_argument("seed", type=int)
    argp.add_argument("sweep_tag", type=str)
    args = argp.parse_args(argv)

    IDX, N, L_sim, k, c = args.IDX, args.N, args.L_sim, args.k, args.c
    rho_g, rho_y, seed, sweep_tag = args.rho_g, args.rho_y, args.seed, args.sweep_tag
    L_infer_list = [int(x) for x in args.L_infer_list.split(",")]
    if c != k:
        raise SystemExit(f"overspec_L is all-shared: expected c == k, got c={c} k={k}")

    h2g_string = args.h2g_string.strip("[]")
    h2g_array = [float(x) for x in h2g_string.split(",")]
    h2g = jnp.array(h2g_array)
    h2g_string_f = h2g_string.replace(",", "_").replace(" ", "")
    gene = IDX.split("/")[-1]

    key = rdm.PRNGKey(seed)
    png_key, x_key = rdm.split(key)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
    L_chol, LD, mu = hf._gen_ld(IDX)
    X = hf.sim_geno(L_chol, N, x_key)
    pheno, selector, png_key = sim_pheno(X, L_sim, k, c, rho_g, rho_y, h2g, png_key)

    # Same layout as the generic driver's prefix with L = L_sim (no L_infer),
    # so the R leg rebuilds it from the same arguments.
    data_prefix = f"{IDX}_{N}_{L_sim}_{k}_{c}_{rho_g}_{rho_y}_{h2g_string_f}_{seed}.{sweep_tag}"
    np.savetxt(f"{data_prefix}.X.sim.tsv", np.array(X), delimiter="\t", fmt="%f")
    np.savetxt(f"{data_prefix}.Y.sim.tsv", np.array(pheno), delimiter="\t", fmt="%f")

    rows = []
    for line, L_infer in enumerate(L_infer_list, start=1):
        meta = {"Gene": gene, "locus": gene, "N": N, "L": L_sim, "k": k, "c": c,
                "rho_g": rho_g, "rho_y": rho_y, "h2g": str(h2g_array),
                "seed": seed, "Line": line, "L_infer": L_infer}

        result = finemap(pheno, X, L_infer, prior_covar_filter=None,
                         check_null_threshold=0)
        scfm_active = scfm_cti_activity(result, L_infer, k)
        susie_active = union_activity(susie_cs_activity(pheno, X, L_infer, k), k)
        cafeh_active = union_activity(cafeh_cs_activity(X, pheno, L_infer, k), k)

        for method, vec in (("scfm", scfm_active), ("susie", susie_active),
                            ("cafeh", cafeh_active)):
            for i in range(k):
                r = dict(meta)
                r.update(method=method, cell_type=i + 1, active=int(vec[i]))
                rows.append(r)
        print(f"arm {line} L_infer={L_infer}: n_active scfm={int(scfm_active.sum())} "
              f"susie={int(susie_active.sum())} cafeh={int(cafeh_active.sum())}", flush=True)

    out = f"{data_prefix}.ct_activity.tsv"
    pd.DataFrame(rows, columns=ACT_COLS).to_csv(out, sep="\t", index=False)
    print(f"Wrote {out}  rows={len(rows)}  arms={L_infer_list}  k={k}")


if __name__ == "__main__":
    main(sys.argv[1:])
