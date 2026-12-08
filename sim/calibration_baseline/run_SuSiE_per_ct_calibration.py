#! /usr/bin/env python
"""
Per-cell-type SuSiE PIPs for the calibration baseline (docs/sim_case_rerun.md,
open decision "per-SNP PIP definition").

Stage 1 (sim_pheno_calibration_baseline.py) persists only SuSiE's factorial
joint PIP. This re-runs the same per-cell-type call, finemap(Y_k, X, L) at
defaults, on the persisted X/Y and keeps the full M x k PIP matrix, so SuSiE
can be scored on the maximum over cell types as well as the joint.

Writes <outdir>/<gene>.susie_per_ct.tsv with columns
  Gene, SNP_index, is_causal, susie_saved, susie_joint, susie_max, pip_ct1..k
`susie_saved` is the Stage 1 value; `susie_joint` is recomputed here and
should reproduce it (X/Y were persisted at 6 decimals).
"""

import argparse as ap
import sys

import numpy as np
import pandas as pd

import jax
import jax.numpy as jnp

from scfm.infer import finemap

jax.config.update("jax_enable_x64", True)
jax.config.update("jax_default_matmul_precision", "highest")


def main(args):
    argp = ap.ArgumentParser(description="Per-cell-type SuSiE PIPs, calibration baseline")
    argp.add_argument("prefix", type=str, help="<gene>_<params>_<seed>.<sweep_tag> file prefix")
    argp.add_argument("L", type=int, help="Number of effects")
    argp.add_argument("gene", type=str)
    argp.add_argument("outdir", type=str)
    args = argp.parse_args(args)

    X = jnp.asarray(np.loadtxt(f"{args.prefix}.X.sim.tsv", delimiter="\t"))
    Y = np.loadtxt(f"{args.prefix}.Y.sim.tsv", delimiter="\t")
    ref = pd.read_csv(f"{args.prefix}.pip_all.whole.tsv", sep="\t")
    ref = ref.sort_values("SNP_index")[["SNP_index", "is_causal", "susie"]]

    M = X.shape[1]
    k = Y.shape[1]
    assert len(ref) == M

    pip_ct = np.zeros((M, k))
    for idx in range(k):
        Y_k = jnp.asarray(Y[:, idx])[:, jnp.newaxis]
        result = finemap(Y_k, X, args.L)
        pip_ct[:, idx] = np.asarray(result.pip_all)
    pip_ct = np.clip(pip_ct, 0.0, 1.0)

    susie_joint = -np.expm1(np.sum(np.log1p(-pip_ct), axis=1))
    susie_max = pip_ct.max(axis=1)

    out = pd.DataFrame({
        "Gene": args.gene,
        "SNP_index": ref["SNP_index"].to_numpy(),
        "is_causal": ref["is_causal"].to_numpy(),
        "susie_saved": ref["susie"].to_numpy(),
        "susie_joint": susie_joint,
        "susie_max": susie_max,
    })
    for idx in range(k):
        out[f"pip_ct{idx + 1}"] = pip_ct[:, idx]
    out.to_csv(f"{args.outdir}/{args.gene}.susie_per_ct.tsv", sep="\t",
               index=False, float_format="%.6g")

    diff = np.abs(susie_joint - ref["susie"].to_numpy())
    print(f"Done SuSiE per-CT: {args.gene} M={M} k={k} "
          f"sum_joint={susie_joint.sum():.2f} sum_saved={ref['susie'].sum():.2f} "
          f"sum_max={susie_max.sum():.2f} max_abs_diff_joint_vs_saved={diff.max():.4f}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
