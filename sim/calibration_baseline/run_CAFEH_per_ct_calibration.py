#! /usr/bin/env python
"""
Per-cell-type CAFEH PIPs for the calibration baseline (docs/sim_case_rerun.md,
open decision "per-SNP PIP definition").

Stage 1 (sim_pheno_calibration_baseline.py) persists only CAFEH's joint PIP
over the variant_report's per-cell-type rows. This re-runs the same call on
the persisted X/Y and keeps the per-cell-type PIPs, so CAFEH can be scored on
the maximum over cell types as well as the joint.

Writes <outdir>/<gene>.cafeh_per_ct.tsv with columns
  Gene, SNP_index, is_causal, cafeh_saved, cafeh_joint, cafeh_max, pip_ct1..k
SNPs absent from the variant_report get 0, as in Stage 1.
"""

import argparse as ap
import sys

import numpy as np
import pandas as pd

from cafeh.cafeh_genotype import fit_cafeh_genotype
from cafeh.model_queries import summary_table


def main(args):
    argp = ap.ArgumentParser(description="Per-cell-type CAFEH PIPs, calibration baseline")
    argp.add_argument("prefix", type=str, help="<gene>_<params>_<seed>.<sweep_tag> file prefix")
    argp.add_argument("L", type=int, help="Number of effects")
    argp.add_argument("gene", type=str)
    argp.add_argument("outdir", type=str)
    args = argp.parse_args(args)

    X = np.loadtxt(f"{args.prefix}.X.sim.tsv", delimiter="\t")
    Y = np.loadtxt(f"{args.prefix}.Y.sim.tsv", delimiter="\t")
    ref = pd.read_csv(f"{args.prefix}.pip_all.whole.tsv", sep="\t")
    ref = ref.sort_values("SNP_index")[["SNP_index", "is_causal", "cafeh"]]

    M = X.shape[1]
    k = Y.shape[1]
    assert len(ref) == M

    cafeh = fit_cafeh_genotype(X.T, Y.T, K=args.L)
    variant_report = summary_table(cafeh, filter_variants=False, max_snps=500, min_p_active=0.5)
    print(f"variant_report columns: {list(variant_report.columns)}  rows: {len(variant_report)}")

    pip_ct = np.zeros((M, k))
    if not variant_report.empty:
        studies = sorted(variant_report["study"].unique(), key=lambda s: int(s))
        col_of = {s: i for i, s in enumerate(studies)}
        for variant_id, study, pip in zip(variant_report["variant_id"],
                                          variant_report["study"],
                                          variant_report["pip"]):
            v = int(variant_id)
            if 0 <= v < M:
                pip_ct[v, col_of[study]] = float(pip)
    pip_ct = np.clip(pip_ct, 0.0, 1.0)

    cafeh_joint = 1 - np.exp(np.sum(np.log1p(-np.clip(pip_ct, None, 1 - 1e-12)), axis=1))
    cafeh_max = pip_ct.max(axis=1)

    out = pd.DataFrame({
        "Gene": args.gene,
        "SNP_index": ref["SNP_index"].to_numpy(),
        "is_causal": ref["is_causal"].to_numpy(),
        "cafeh_saved": ref["cafeh"].to_numpy(),
        "cafeh_joint": cafeh_joint,
        "cafeh_max": cafeh_max,
    })
    for idx in range(k):
        out[f"pip_ct{idx + 1}"] = pip_ct[:, idx]
    out.to_csv(f"{args.outdir}/{args.gene}.cafeh_per_ct.tsv", sep="\t",
               index=False, float_format="%.6g")

    diff = np.abs(cafeh_joint - ref["cafeh"].to_numpy())
    print(f"Done CAFEH per-CT: {args.gene} M={M} k={k} "
          f"sum_joint={cafeh_joint.sum():.2f} sum_saved={ref['cafeh'].sum():.2f} "
          f"sum_max={cafeh_max.sum():.2f} max_abs_diff_joint_vs_saved={diff.max():.4f}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
