#! /usr/bin/env python
# Score Power-of-causal-cell-type (per replicate, pooled) for the all-shared
# sweep_k main figure.
#
# Input : results/sim_all_shared/sweep_k_ct_activity_allgenes.tsv
#         (long: Gene, seed, Line, c, k, method, cell_type, active) for the five
#         methods scfm / susie / mv_susie / cafeh / case.
# Truth : all-shared => every cell type is causal (c == k). There are NO null
#         cell types, so FDR-of-cell-type is undefined / 0 by construction and
#         is NOT scored here (MASTER §9.1 decision 2026-06-27, option a).
# Metric: per (Gene, seed, Line, method) replicate,
#           n_active_true = sum(active)        [all CTs are causal]
#           power         = n_active_true / k  [recall over the k causal CTs;
#                                               no-call => power 0, never NaN]
# Output: celltype_power_per_replicate.tsv  (one row per replicate x method)
#         celltype_power_by_k.tsv           (mean +/- 95% CI per method x k)

import numpy as np
import pandas as pd

RES = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/results/sim_all_shared"
src = f"{RES}/sweep_k_ct_activity_allgenes.tsv"

df = pd.read_csv(src, sep="\t")
for col in ("c", "k", "cell_type", "active", "seed", "Line"):
    df[col] = pd.to_numeric(df[col], errors="coerce").astype("Int64")

# Sanity: in the all-shared grid c must equal k (every cell type causal).
bad = df[df["c"] != df["k"]]
if len(bad):
    raise SystemExit(
        f"Expected c == k (all-shared) for every row; found {len(bad)} rows "
        f"with c != k. Wrong activity file?"
    )

grp_keys = ["Gene", "seed", "Line", "k", "method"]
rep = (
    df.groupby(grp_keys, as_index=False)
      .agg(n_active_true=("active", "sum"))
)
# Power (recall): fraction of the k causal cell types recovered. Always defined;
# a method that calls nothing active scores power 0 (not NaN).
rep["power"] = rep["n_active_true"] / rep["k"].astype(float)
rep.to_csv(f"{RES}/celltype_power_per_replicate.tsv", sep="\t", index=False)


def _mean_ci(vals):
    n = len(vals)
    mean = vals.mean() if n else np.nan
    sd = vals.std(ddof=1) if n > 1 else 0.0
    se = sd / np.sqrt(n) if n else np.nan
    return mean, se, (mean - 1.96 * se if n else np.nan), (mean + 1.96 * se if n else np.nan)


def summarize(g):
    p_mean, p_se, p_lo, p_hi = _mean_ci(g["power"])
    return pd.Series({
        "n_total": len(g),
        "mean_power": p_mean, "power_se": p_se,
        "power_ci_lo": p_lo, "power_ci_hi": p_hi,
        "mean_n_active": g["n_active_true"].mean(),
    })


by_k = (rep.groupby(["method", "k"], as_index=False)
           .apply(summarize, include_groups=False)
           .reset_index(drop=True))
by_k.to_csv(f"{RES}/celltype_power_by_k.tsv", sep="\t", index=False)

print(f"Replicates: {len(rep)}  ({rep['method'].nunique()} methods, "
      f"k in {sorted(rep['k'].dropna().unique().tolist())})")
print(by_k.to_string(index=False))
