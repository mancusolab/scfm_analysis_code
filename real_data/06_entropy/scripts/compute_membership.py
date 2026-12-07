"""Phase-3: per-CT membership over the 9-CT OneK1K universe.

Reads the long-format `all_effects_entropy.tsv` and produces a wide-format
membership table at *effect* granularity.

Universe: scFM eGenes (3,139). CS-pass filter: `top_pip.notna()` (the
effect carries a passing credible set).

Membership rule (per memory `feedback_kept_at_0.8_retired` and
`real_data_stage06_membership.md` §"The membership rule"):

  For CTs PRESENT in the gene  : m_i = 1 iff p_i >= 1 / (2 * k_gene)
  For CTs ABSENT  from the gene: m_i = 0 by construction

Output: `output/effect_celltype_membership.tsv`
  cols: gene, effect, top_pip_snp, top_pip, H_tilde, k,
        m_T4 m_T8 m_NK m_Plasma m_BMem m_BIN m_MonoC m_MonoNC m_DC,
        n_active_CT, dominant_celltype, sharing_class
"""

import os
import pandas as pd
import numpy as np

ROOT     = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/06_entropy"
IN_TSV   = os.environ.get("IN_TSV", f"{ROOT}/output/all_effects_entropy.tsv")
OUT_TSV  = os.environ.get("OUT_TSV", f"{ROOT}/output/effect_celltype_membership.tsv")

# Fixed display order — keep in sync with plot_upset_celltype.R and legacy
# OneK1K CT palette (lymphoid first, myeloid last).
CT_ORDER = ["T4", "T8", "NK", "Plasma", "BMem", "BIN", "MonoC", "MonoNC", "DC"]


def main():
    df = pd.read_csv(IN_TSV, sep="\t")
    print(f"Loaded {len(df):,} long rows from {IN_TSV}")

    pe = df.drop_duplicates(subset=["gene", "effect"]).copy()
    cs_pass = pe["top_pip"].notna()
    pe = pe.loc[cs_pass, ["gene", "effect", "top_pip_snp", "top_pip",
                          "H_tilde", "k"]].copy()
    print(f"CS-pass effects: {len(pe):,}  ({pe['gene'].nunique():,} eGenes)")

    cs_keys = set(zip(pe["gene"], pe["effect"]))
    long_cs = df[df.set_index(["gene", "effect"]).index.isin(cs_keys)].copy()

    long_cs["p_thr"] = 1.0 / (2.0 * long_cs["k"])
    long_cs["m_i"]   = (long_cs["p_i"] >= long_cs["p_thr"]).astype(int)

    wide = long_cs.pivot_table(
        index=["gene", "effect"], columns="cell_type",
        values="m_i", fill_value=0, aggfunc="max",
    ).astype(int)
    for ct in CT_ORDER:
        if ct not in wide.columns:
            wide[ct] = 0
    wide = wide[CT_ORDER]
    wide.columns = [f"m_{c}" for c in CT_ORDER]
    wide = wide.reset_index()

    p_wide = long_cs.pivot_table(
        index=["gene", "effect"], columns="cell_type",
        values="p_i", fill_value=np.nan, aggfunc="max",
    )
    for ct in CT_ORDER:
        if ct not in p_wide.columns:
            p_wide[ct] = np.nan
    p_wide = p_wide[CT_ORDER]
    dom_idx = p_wide.idxmax(axis=1, skipna=True)
    dom = pd.DataFrame({"gene": [g for g, _ in p_wide.index],
                        "effect": [e for _, e in p_wide.index],
                        "dominant_celltype": dom_idx.values})

    out = pe.merge(wide, on=["gene", "effect"], how="left")
    out = out.merge(dom, on=["gene", "effect"], how="left")

    m_cols = [f"m_{c}" for c in CT_ORDER]
    out["n_active_CT"] = out[m_cols].sum(axis=1)

    def classify(row):
        n = row["n_active_CT"]
        k = row["k"]
        if n == 0:
            return "none"
        if n == 1:
            return "CTS"
        if n >= k:
            return "shared"
        return "partial"

    out["sharing_class"] = out.apply(classify, axis=1)

    col_order = (["gene", "effect", "top_pip_snp", "top_pip", "H_tilde",
                  "k"] + m_cols
                 + ["n_active_CT", "dominant_celltype", "sharing_class"])
    out = out[col_order]

    # --- L=10 redundancy dedup ---
    # scFM occasionally emits multiple effect modules that converge on the
    # same logical CS (identical top SNP and identical per-CT loadings). These
    # are not distinct signals; collapse to one row per (gene, top_pip_snp,
    # m_<CT>, rounded H̃). Keeps the lowest effect index as representative.
    n_pre = len(out)
    H_round = out["H_tilde"].round(6)
    dedup_keys = ["gene", "top_pip_snp"] + m_cols + [H_round.rename("H_round")]
    out = (out.assign(_H_round=H_round)
              .sort_values(["gene", "effect"])
              .drop_duplicates(subset=["gene", "top_pip_snp", "_H_round"] + m_cols,
                               keep="first")
              .drop(columns=["_H_round"])
              .reset_index(drop=True))
    n_post = len(out)
    print(f"Dedup: {n_pre:,} -> {n_post:,} rows  ({n_pre - n_post} L=10 clones removed)")

    os.makedirs(os.path.dirname(OUT_TSV), exist_ok=True)
    out.to_csv(OUT_TSV, sep="\t", index=False)
    print(f"\nWrote {OUT_TSV}  ({len(out):,} rows)")

    print("\n=== sharing_class ===")
    print(out["sharing_class"].value_counts().to_string())
    print("\n=== n_active_CT ===")
    print(out["n_active_CT"].value_counts().sort_index().to_string())
    print("\n=== membership column sums (m_<CT>) ===")
    print(out[m_cols].sum().to_string())
    print("\n=== sharing_class x k ===")
    print(pd.crosstab(out["sharing_class"], out["k"]).to_string())


if __name__ == "__main__":
    main()
