#! /usr/bin/env python
# Score cell type power for one supplementary all-shared sweep;
# generalises sweep_k/score_celltype_power_sweep_k.py.
#
# Usage : python score_celltype_power_supp.py <sweep> <x_col>
#         sweep in {N, L, h2g, rho_g, rho_e, overspec_L}; x_col is the column
#         of the ct_activity table that varies along the sweep (N, L, h2g,
#         rho_g, rho_y -- the rho_e TSV column is named rho_y, legacy; L_infer
#         for overspec_L, whose table carries L = L_sim plus an L_infer column).
# Input : results/sim_all_shared/sweep_<sweep>_ct_activity_allgenes.tsv
#         (long: Gene, locus, N, L, k, c, rho_g, rho_y, h2g, seed, Line,
#         method, cell_type, active; five methods).
# Truth : all-shared => every cell type is causal (c == k); only power is
#         scored (MASTER section 9.1 decision 2026-06-27, option a).
# Metric: per (Gene, seed, Line, method) replicate,
#           power = n_active / k   [no-call => 0, never NaN]
# Output: celltype_power_per_replicate_<sweep>.tsv
#         celltype_power_by_<x_col>.tsv  (mean +/- 95% CI per method x x_col;
#         read by plot_ct_power_panel_case() in sim/_style/panel_helpers_with_case.R)

import sys
import numpy as np
import pandas as pd

if len(sys.argv) != 3:
    raise SystemExit("usage: score_celltype_power_supp.py <sweep> <x_col>")
sweep, x_col = sys.argv[1], sys.argv[2]
RES = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/results/sim_all_shared"
src = f"{RES}/sweep_{sweep}_ct_activity_allgenes.tsv"

df = pd.read_csv(src, sep="\t")
for col in ("c", "k", "cell_type", "active", "seed", "Line"):
    df[col] = pd.to_numeric(df[col], errors="coerce").astype("Int64")
if x_col == "h2g":
    # "[0.05, 0.05, ...]" -> per-cell-type value (identical across cell types)
    df["h2g"] = df["h2g"].astype(str).str.strip("[]").str.split(",").str[0].str.strip().astype(float)
else:
    df[x_col] = pd.to_numeric(df[x_col], errors="coerce")

bad = df[df["c"] != df["k"]]
if len(bad):
    raise SystemExit(f"Expected c == k (all-shared) for every row; found {len(bad)} rows with c != k.")

grp_keys = ["Gene", "seed", "Line", x_col, "k", "method"]
rep = df.groupby(grp_keys, as_index=False).agg(n_active_true=("active", "sum"))
rep["power"] = rep["n_active_true"] / rep["k"].astype(float)
rep.to_csv(f"{RES}/celltype_power_per_replicate_{sweep}.tsv", sep="\t", index=False)

exp_methods = {"scfm", "susie", "cafeh", "mv_susie", "case"}
got = set(rep["method"].unique())
if got != exp_methods:
    raise SystemExit(f"methods present {sorted(got)} != expected {sorted(exp_methods)}")


def _mean_ci(vals):
    n = len(vals)
    mean = vals.mean() if n else np.nan
    sd = vals.std(ddof=1) if n > 1 else 0.0
    se = sd / np.sqrt(n) if n else np.nan
    return mean, se, (mean - 1.96 * se if n else np.nan), (mean + 1.96 * se if n else np.nan)


# plain aggregation (no groupby.apply) so it runs on the login node's pandas
# 2.0 as well as the newer conda environments
by_x = (rep.groupby(["method", x_col], as_index=False)
           .agg(n_total=("power", "size"),
                mean_power=("power", "mean"),
                power_sd=("power", lambda v: v.std(ddof=1) if len(v) > 1 else 0.0),
                mean_n_active=("n_active_true", "mean")))
by_x["power_se"] = by_x["power_sd"] / np.sqrt(by_x["n_total"])
by_x["power_ci_lo"] = by_x["mean_power"] - 1.96 * by_x["power_se"]
by_x["power_ci_hi"] = by_x["mean_power"] + 1.96 * by_x["power_se"]
by_x = by_x[["method", x_col, "n_total", "mean_power", "power_se",
             "power_ci_lo", "power_ci_hi", "mean_n_active"]]
out = f"{RES}/celltype_power_by_{x_col}.tsv"
by_x.to_csv(out, sep="\t", index=False)
print(f"Replicates: {len(rep)}  ({rep['method'].nunique()} methods, "
      f"{x_col} in {sorted(rep[x_col].dropna().unique().tolist())})")
print(by_x.to_string(index=False))
print("Wrote", out)
