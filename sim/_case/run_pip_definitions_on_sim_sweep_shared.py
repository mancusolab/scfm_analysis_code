#! /usr/bin/env python
"""
Per-SNP PIP definitions for SuSiE and CAFEH on the sweep simulations
(PREVIEW, docs/sim_case_rerun.md).

sim_pheno_sweep_shared.py persists one PIP per causal SNP for each method:
SuSiE's factorial joint over k per-cell-type fits, and CAFEH's factorial joint
over the summary_table's per-cell-type PIPs. This re-runs the same two calls
on the persisted X/Y and records, at the causal SNPs:

  susie_joint   1 - prod_c(1 - pip_c)   (reproduces the persisted value)
  susie_max     max_c pip_c
  cafeh_joint   1 - prod_c(1 - study_pip_c)   (reproduces the persisted value)
  cafeh_max     max_c study_pip_c
  cafeh_native  CAFEH's own per-variant PIP, model.get_pip()

Writes <outdir>/<prefix>.pip_defs.tsv, one row per causal SNP. With
--all-snps it also writes <outdir>/<prefix>.pip_defs_all.tsv over every SNP
(used for the calibration baseline). Nothing in the sim data directory is
modified. Credible sets are not recomputed; they do not depend on the choice.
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


def joint(pip_ct):
    return -np.expm1(np.sum(np.log1p(-np.clip(pip_ct, 0.0, 1 - 1e-12)), axis=1))


def main(args):
    argp = ap.ArgumentParser(description="SuSiE / CAFEH per-SNP PIP definitions")
    argp.add_argument("prefix", type=str, help="<gene>_<params>_<seed>.<sweep_tag> file prefix")
    argp.add_argument("L", type=int, help="Number of effects")
    argp.add_argument("outdir", type=str)
    argp.add_argument("--all-snps", action="store_true",
                      help="Also write every SNP (needs <prefix>.pip_all.whole.tsv)")
    args = argp.parse_args(args)

    X = np.loadtxt(f"{args.prefix}.X.sim.tsv", delimiter="\t")
    Y = np.loadtxt(f"{args.prefix}.Y.sim.tsv", delimiter="\t")
    causal = pd.read_csv(f"{args.prefix}.pip.tsv", sep="\t")
    M = X.shape[1]
    k = Y.shape[1]

    # ---- SuSiE, one fit per cell type (finemap defaults, as in the sweep) ----
    X_j = jnp.asarray(X)
    susie_ct = np.zeros((M, k))
    for idx in range(k):
        Y_k = jnp.asarray(Y[:, idx])[:, jnp.newaxis]
        susie_ct[:, idx] = np.asarray(finemap(Y_k, X_j, args.L).pip_all)
    susie_ct = np.clip(susie_ct, 0.0, 1.0)

    # ---- CAFEH, one joint fit ----
    cafeh = fit_cafeh_genotype(X.T, Y.T, K=args.L)
    cafeh_ct = np.clip(np.asarray(cafeh.get_study_pip()).T, 0.0, 1.0)   # M x k
    cafeh_native = np.clip(np.asarray(cafeh.get_pip()), 0.0, 1.0)       # M

    defs = pd.DataFrame({
        "SNP_index": np.arange(M, dtype=int),
        "susie_joint": joint(susie_ct),
        "susie_max": susie_ct.max(axis=1),
        "cafeh_joint": joint(cafeh_ct),
        "cafeh_max": cafeh_ct.max(axis=1),
        "cafeh_native": cafeh_native,
    })

    meta_cols = ["Gene", "locus", "N", "L", "k", "c", "rho_g", "rho_y", "h2g", "seed"]
    out = causal[meta_cols + ["SNP_index", "susie", "cafeh"]].rename(
        columns={"susie": "susie_saved", "cafeh": "cafeh_saved"})
    out = out.merge(defs, on="SNP_index", how="left")
    out.to_csv(f"{args.outdir}/{args.prefix}.pip_defs.tsv", sep="\t",
               index=False, float_format="%.6g")

    if args.all_snps:
        ref = pd.read_csv(f"{args.prefix}.pip_all.whole.tsv", sep="\t")
        ref = ref[["Gene", "SNP_index", "is_causal", "susie", "cafeh"]].rename(
            columns={"susie": "susie_saved", "cafeh": "cafeh_saved"})
        ref.merge(defs, on="SNP_index", how="left").to_csv(
            f"{args.outdir}/{args.prefix}.pip_defs_all.tsv", sep="\t",
            index=False, float_format="%.6g")

    d_susie = float(np.abs(out["susie_joint"] - out["susie_saved"]).max())
    d_cafeh = float(np.abs(out["cafeh_joint"] - out["cafeh_saved"]).max())
    print(f"Done PIP definitions: {args.prefix.split('_')[0]} M={M} k={k} "
          f"diff_susie_joint_vs_saved={d_susie:.4f} diff_cafeh_joint_vs_saved={d_cafeh:.4f} "
          f"sum_cafeh_joint={defs['cafeh_joint'].sum():.2f} "
          f"sum_cafeh_native={defs['cafeh_native'].sum():.2f} "
          f"sum_susie_max={defs['susie_max'].sum():.2f}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
