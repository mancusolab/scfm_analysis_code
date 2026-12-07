#! /usr/bin/env python
"""
Merge and score the extra PREVIEW outputs (docs/sim_case_rerun.md):

  cs_size <tag>   credible-set size per signal (SuSiE, CASE, CASE previous)
                  -> output/<figure dir>/<tag>_allgenes_sim_results_cs_size_signal.tsv
  ct_k            CASE cell-type power, all-shared sweep_k (Figure 2)
                  -> results/sim_all_shared/celltype_power_by_k_case_nullV.tsv
  ct_c            CASE cell-type FDR (per credible set) and power (per gene),
                  partially shared sweep_c (Figure 3)
                  -> results/sim_celltype_membership/celltype_fdr_by_c_case_nullV.tsv

The cell-type scoring repeats score_celltype_power_sweep_k.py and
score_celltype_fdr.py for the single method `case`. Existing result tables
are not modified.
"""

import glob
import os
import sys

import numpy as np
import pandas as pd

BASE = "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
SCRATCH = f"/scratch1/{os.environ['USER']}/case_rerun_preview"


def read_all(pattern, expect=None):
    files = sorted(glob.glob(pattern))
    if expect is not None and len(files) != expect:
        print(f"WARNING: {len(files)} files match {pattern}, expected {expect}")
    frames = [pd.read_csv(f, sep="\t") for f in files]
    frames = [f for f in frames if len(f)]
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(), len(files)


def mean_ci(vals):
    n = len(vals)
    mean = vals.mean() if n else np.nan
    sd = vals.std(ddof=1) if n > 1 else 0.0
    se = sd / np.sqrt(n) if n else np.nan
    return mean, se, (mean - 1.96 * se if n else np.nan), (mean + 1.96 * se if n else np.nan)


def to_int(df, cols):
    for col in cols:
        df[col] = pd.to_numeric(df[col], errors="coerce").astype("Int64")
    return df


# tag -> (figure output dir, parameter lines per gene, x variable).
# sweep_k / sweep_c: Figures 2 / 3 (2026-09-27/30). The five supplementary
# all-shared sweeps were added 2026-10-25 (per-signal credible-set FDR, Phase D
# of docs/sim_case_rerun.md; launcher run_cs_signal_fdr_supp.sh).
CS_SIZE_TAGS = {
    "sweep_k_final":     ("sim_all_shared",       5, "k"),
    "sweep_c_final":     ("sim_partially_shared", 3, "c"),
    "sweep_N_final":     ("sim_all_shared",       3, "N"),
    "sweep_L_final":     ("sim_all_shared",       3, "L"),
    "sweep_h2g_final":   ("sim_all_shared",       3, "h2g"),
    "sweep_rho_e_final": ("sim_all_shared",       4, "rho_y"),
    "sweep_rho_g_final": ("sim_all_shared",       4, "rho_g"),
}


def cs_size(tag):
    out_dir, n_lines, xvar = CS_SIZE_TAGS[tag]
    df, n = read_all(f"{SCRATCH}/{tag}_cs_size/*.cs_size_signal.tsv", 200 * n_lines)
    if n != 200 * n_lines:
        sys.exit(f"{tag}: refusing to merge an incomplete set ({n} of {200 * n_lines} files)")
    out = f"{BASE}/output/{out_dir}/{tag}_allgenes_sim_results_cs_size_signal.tsv"
    df.to_csv(out, sep="\t", index=False)
    print(f"wrote {out} ({n} files, {len(df)} rows)")
    print(df.groupby(["method", xvar])[["size_union", "mean_set_size"]].mean().round(2)
            .unstack(xvar).to_string())
    if "has_causal" in df.columns:
        # Per-signal credible-set FDR per x level (replicates with no signal count 0).
        rep = (df.groupby(["Gene", "seed", xvar, "method"])["has_causal"]
                 .apply(lambda h: float((h == 0).mean())).reset_index(name="fdr"))
        print("per-signal CS FDR (mean over replicates that reported >= 1 signal):")
        print(rep.groupby(["method", xvar])["fdr"].mean().round(3).unstack(xvar).to_string())


def ct_k():
    res = f"{BASE}/results/sim_all_shared"
    df, n = read_all(f"{SCRATCH}/ctact_sweepk/*.ct_activity.case_nullV.tsv", 1000)
    df = to_int(df, ["c", "k", "cell_type", "active", "seed", "Line"])
    assert (df["c"] == df["k"]).all(), "expected c == k (all-shared)"
    rep = (df.groupby(["Gene", "seed", "Line", "k", "method"], as_index=False)
             .agg(n_active_true=("active", "sum")))
    rep["power"] = rep["n_active_true"] / rep["k"].astype(float)
    rows = []
    for (method, k), g in rep.groupby(["method", "k"]):
        m, se, lo, hi = mean_ci(g["power"])
        rows.append({"method": method, "k": int(k), "n_total": len(g),
                     "mean_power": m, "power_se": se, "power_ci_lo": lo,
                     "power_ci_hi": hi, "mean_n_active": g["n_active_true"].mean()})
    by_k = pd.DataFrame(rows)
    out = f"{res}/celltype_power_by_k_case_nullV.tsv"
    by_k.to_csv(out, sep="\t", index=False)
    print(f"wrote {out} ({n} files)")
    print(by_k.round(3).to_string(index=False))


def ct_c():
    res = f"{BASE}/results/sim_celltype_membership"
    keys = ["Gene", "seed", "Line", "c", "k", "method"]

    def load(pattern, expect):
        df, n = read_all(pattern, expect)
        df = to_int(df, ["c", "k", "cell_type", "active", "seed", "Line"])
        df["is_null"] = df["cell_type"] > df["c"]
        df["active_null"] = df["active"] * df["is_null"].astype(int)
        df["active_true"] = df["active"] * (~df["is_null"]).astype(int)
        return df

    cs = load(f"{SCRATCH}/ctfdr/*.ct_activity_cs.case_nullV.tsv", 800)
    cs["cs_id"] = cs["cs_id"].astype(str)
    per_cs = (cs.groupby(keys + ["cs_id"], as_index=False)
                .agg(n_active=("active", "sum"), n_active_null=("active_null", "sum")))
    per_cs["fdp"] = np.where(per_cs["n_active"] > 0,
                             per_cs["n_active_null"] / per_cs["n_active"], np.nan)

    gene = load(f"{SCRATCH}/ctfdr/*.ct_activity.case_nullV.tsv", 800)
    rep = (gene.groupby(keys, as_index=False)
               .agg(n_active=("active", "sum"), n_active_null=("active_null", "sum"),
                    n_active_true=("active_true", "sum")))
    rep["fdr"] = np.where(rep["n_active"] > 0, rep["n_active_null"] / rep["n_active"], np.nan)
    rep["power"] = rep["n_active_true"] / rep["c"].astype(float)

    rows = []
    for (method, c), g_rep in rep.groupby(["method", "c"]):
        g_cs = per_cs[(per_cs["method"] == method) & (per_cs["c"] == c)]
        f, f_se, f_lo, f_hi = mean_ci(g_cs["fdp"].dropna())
        fg, fg_se, fg_lo, fg_hi = mean_ci(g_rep["fdr"].dropna())
        p, p_se, p_lo, p_hi = mean_ci(g_rep["power"])
        rows.append({"method": method, "c": int(c), "n_total": len(g_rep),
                     "n_cs": len(g_cs),
                     "no_call_rate": (g_rep["n_active"] == 0).mean(),
                     "mean_fdr": f, "fdr_se": f_se, "fdr_ci_lo": f_lo, "fdr_ci_hi": f_hi,
                     "mean_power": p, "power_se": p_se,
                     "power_ci_lo": p_lo, "power_ci_hi": p_hi,
                     "mean_n_active": g_rep["n_active"].mean(),
                     "mean_fdr_gene": fg, "fdr_gene_ci_lo": fg_lo,
                     "fdr_gene_ci_hi": fg_hi})
    by_c = pd.DataFrame(rows)
    out = f"{res}/celltype_fdr_by_c_case_nullV.tsv"
    by_c.to_csv(out, sep="\t", index=False)
    print(f"wrote {out}")
    print(by_c[["method", "c", "n_total", "n_cs", "no_call_rate", "mean_fdr",
                "mean_power", "mean_n_active"]].round(3).to_string(index=False))


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "cs_size":
        cs_size(sys.argv[2])
    elif what == "ct_k":
        ct_k()
    elif what == "ct_c":
        ct_c()
    else:
        sys.exit(f"unknown: {what}")
