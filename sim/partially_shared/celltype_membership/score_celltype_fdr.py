#! /usr/bin/env python
# Score the active-cell-type FDP (PER CREDIBLE SET) and power (per gene).
#
# Inputs (results/sim_celltype_membership/):
#   sweep_c_ct_activity_cs_allgenes.tsv  long: Gene, seed, Line, c, k, method,
#                                        cs_id, cell_type, active  (one row per
#                                        credible set x cell type; a method with
#                                        no CS in a replicate has no rows)
#   sweep_c_ct_activity_allgenes.tsv     long: Gene, seed, Line, c, k, method,
#                                        cell_type, active  (gene-level union;
#                                        every replicate present) -> power and
#                                        no-call rate
# Truth : the first c of k cell types are causal; cell_type > c are NULL.
#
# FDP  (per credible set; MASTER.md §9.1 decision 2026-09-23):
#         per (Gene, seed, Line, method, cs_id):
#           n_active      = sum(active)
#           n_active_null = sum(active & cell_type > c)   [false positives]
#           fdp           = n_active_null / n_active   (NaN if n_active == 0)
#         mean +/- 95% CI over all credible sets with >= 1 active cell type.
#       Until 2026-09-23 this was per gene (union of active CTs over the gene's
#       CSs, one ratio per replicate). That number is still emitted as
#       mean_fdr_gene / fdr_gene_ci_* for reference; the figure reads mean_fdr.
# Power (per gene, unchanged): n_active_true / c over ALL replicates
#       (no-call => 0), from the gene-level union table.
#
# Output: celltype_fdr_per_cs.tsv         (one row per credible set)
#         celltype_fdr_per_replicate.tsv  (one row per replicate x method;
#                                          gene-level fdr + power, as before)
#         celltype_fdr_by_c.tsv           (mean +/- 95% CI per method x c)

import numpy as np
import pandas as pd

RES = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/results/sim_celltype_membership"
src_cs = f"{RES}/sweep_c_ct_activity_cs_allgenes.tsv"
src_gene = f"{RES}/sweep_c_ct_activity_allgenes.tsv"

grp_keys = ["Gene", "seed", "Line", "c", "k", "method"]


def _load(path):
    df = pd.read_csv(path, sep="\t")
    for col in ("c", "k", "cell_type", "active", "seed", "Line"):
        df[col] = pd.to_numeric(df[col], errors="coerce").astype("Int64")
    df["is_null"] = df["cell_type"] > df["c"]
    df["active_null"] = df["active"] * df["is_null"].astype(int)
    df["active_true"] = df["active"] * (~df["is_null"]).astype(int)
    return df


def _mean_ci(vals):
    n = len(vals)
    mean = vals.mean() if n else np.nan
    sd = vals.std(ddof=1) if n > 1 else 0.0
    se = sd / np.sqrt(n) if n else np.nan
    return mean, se, (mean - 1.96 * se if n else np.nan), (mean + 1.96 * se if n else np.nan)


# ---------------------------------------------------------------- per CS FDP
cs = _load(src_cs)
cs["cs_id"] = cs["cs_id"].astype(str)
per_cs = (cs.groupby(grp_keys + ["cs_id"], as_index=False)
            .agg(n_active=("active", "sum"),
                 n_active_null=("active_null", "sum"),
                 n_active_true=("active_true", "sum")))
per_cs["fdp"] = np.where(per_cs["n_active"] > 0,
                         per_cs["n_active_null"] / per_cs["n_active"], np.nan)
per_cs.to_csv(f"{RES}/celltype_fdr_per_cs.tsv", sep="\t", index=False)

# ------------------------------------------------- per gene (power, no-call)
gene = _load(src_gene)
rep = (gene.groupby(grp_keys, as_index=False)
           .agg(n_active=("active", "sum"),
                n_active_null=("active_null", "sum"),
                n_active_true=("active_true", "sum")))
rep["fdr"] = np.where(rep["n_active"] > 0,
                      rep["n_active_null"] / rep["n_active"], np.nan)
rep["power"] = rep["n_active_true"] / rep["c"].astype(float)
n_cs_rep = per_cs.groupby(grp_keys, as_index=False).agg(n_cs=("cs_id", "size"))
rep = rep.merge(n_cs_rep, on=grp_keys, how="left").fillna({"n_cs": 0})
rep["n_cs"] = rep["n_cs"].astype(int)
rep.to_csv(f"{RES}/celltype_fdr_per_replicate.tsv", sep="\t", index=False)

# Consistency check: union of the per-CS active sets == gene-level union.
cs_union = (cs.groupby(grp_keys + ["cell_type"], as_index=False)["active"].max())
chk = gene.merge(cs_union, on=grp_keys + ["cell_type"], how="left",
                 suffixes=("_gene", "_cs")).fillna({"active_cs": 0})
mismatch = int((chk["active_gene"] != chk["active_cs"]).sum())
print(f"Union consistency: {mismatch} mismatching (replicate, method, cell_type) "
      f"rows out of {len(chk)}")


# --------------------------------------------------------- aggregate by c
def summarize(g_rep, g_cs):
    fdp_cs = g_cs["fdp"].dropna()
    f_mean, f_se, f_lo, f_hi = _mean_ci(fdp_cs)
    fg = g_rep["fdr"].dropna()
    g_mean, g_se, g_lo, g_hi = _mean_ci(fg)
    p_mean, p_se, p_lo, p_hi = _mean_ci(g_rep["power"])
    return {
        "n_total": len(g_rep),
        "n_cs": len(g_cs),
        "n_used_fdr": len(fdp_cs),
        "no_call_rate": (g_rep["n_active"] == 0).mean(),
        "mean_fdr": f_mean, "fdr_se": f_se, "fdr_ci_lo": f_lo, "fdr_ci_hi": f_hi,
        "mean_power": p_mean, "power_se": p_se, "power_ci_lo": p_lo, "power_ci_hi": p_hi,
        "mean_n_active": g_rep["n_active"].mean(),
        "mean_n_cs": g_rep["n_cs"].mean(),
        "n_used_fdr_gene": len(fg),
        "mean_fdr_gene": g_mean, "fdr_gene_se": g_se,
        "fdr_gene_ci_lo": g_lo, "fdr_gene_ci_hi": g_hi,
    }


out = []
for (method, c), g_rep in rep.groupby(["method", "c"]):
    g_cs = per_cs[(per_cs["method"] == method) & (per_cs["c"] == c)]
    row = {"method": method, "c": int(c)}
    row.update(summarize(g_rep, g_cs))
    out.append(row)
by_c = pd.DataFrame(out)
by_c.to_csv(f"{RES}/celltype_fdr_by_c.tsv", sep="\t", index=False)

print(f"Replicates: {len(rep)}  credible sets: {len(per_cs)}  "
      f"({rep['method'].nunique()} methods, c in {sorted(rep['c'].dropna().unique().tolist())})")
print(by_c[["method", "c", "n_total", "n_cs", "n_used_fdr", "no_call_rate",
            "mean_fdr", "fdr_ci_lo", "fdr_ci_hi", "mean_fdr_gene",
            "mean_power", "mean_n_active"]].round(3).to_string(index=False))
