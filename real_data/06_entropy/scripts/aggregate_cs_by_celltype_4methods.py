"""Per-cell-type fine-mapped-effect counts for scFM / mvSuSiE / SuSiE / CASE
over a gene universe: the 4-way consensus eGenes (2026-09-30, default) or,
since 2026-10-04 (advisor feedback), the union of the four methods' eGene
lists (output/egenes_union_4methods.txt, tag `union`).

Successor to aggregate_susie_cs_by_celltype.py (scFM-eGene universe, SuSiE
only). One count = one (effect, cell type) pair:

  scFM     effect_celltype_membership.tsv, rows with gene in the universe,
           column sums of m_<CT>  (m = 1 iff p_i >= 1/(2 k)); identical to
           the upset set-size rule in plot_upset_celltype.R.
  mvSuSiE  mvsusie/<gene>.mvsusie.res.cs_lfsr.tsv (one row per credible set,
           per-CT lfsr within the effect; written by
           11_sldsc/scripts/run_mvsusie_cs_lfsr.r). CT active iff
           lfsr <= 0.01 (paper convention). Row-based, so the 1-based CS
           index bug of the rerun_2026_04 files never enters.
  SuSiE    susie/<gene>.susie.res.cs.size.celltype<k>.tsv, k mapped via
           <gene>.cell_types.txt; non-blank rows per (gene, CT) — the loop of
           aggregate_susie_cs_by_celltype.py.
  CASE     01_run_methods/output/case/<gene>.case.cs_ct.tsv (one row per SNP
           of a native per-CT credible set, `signal` = merged gene-level
           signal). Count distinct (signal, cell_type) pairs per gene
           (user decision 2026-09-30: per signal x active cell type, the
           scFM / mvSuSiE unit, not per native set).

Genes with no file for a method count 0 for that method (the gene is still
in the universe, as for SuSiE before); missing files are logged. Such genes
get explicit 0 rows (zero_rows), so n_genes_tested counts them.

Usage:
  python aggregate_cs_by_celltype_4methods.py [universe.txt] [out_dir] [tag]

Outputs (default real_data/06_entropy/output/; `_<tag>` before .tsv if given):
  cs_count_by_celltype_4methods.tsv
    cols: method, cell_type, n_effects, n_genes_tested, n_genes_with_effect
  cs_per_gene_by_celltype_4methods.tsv   long, per (gene, method, CT)
    cols: gene, method, cell_type, n_effects
"""

import os
import sys
import pandas as pd

V2_ROOT      = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data"
GENOTYPE_DIR = "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype"
CASE_DIR     = f"{V2_ROOT}/01_run_methods/output/case"
# SuSiE: unified rerun of 2026-11-09 (one susieR fit per gene writes stacked
# and per-cell-type credible sets and PIPs; docs/real_data_stage01_unified_rerun.md).
SUSIE_DIR    = os.environ.get("SUSIE_DIR", f"{V2_ROOT}/01_run_methods/output/susie")
MVSUSIE_DIR  = os.environ.get("MVSUSIE_DIR", f"{V2_ROOT}/01_run_methods/output/mvsusie")
CAFEH_DIR    = f"{V2_ROOT}/01_run_methods/output/cafeh"   # 2026-10-06, exploratory 5th series
MEMB_TSV     = f"{V2_ROOT}/06_entropy/output/effect_celltype_membership.tsv"
UNIVERSE_DEFAULT = (f"{V2_ROOT}/08_method_comparison/output/with_case/04_egenes/"
                    "common_egenes_4methods_case.tsv")
OUT_DIR_DEFAULT  = f"{V2_ROOT}/06_entropy/output"

LFSR_THRESHOLD = 0.01
CT_ORDER = ["T4", "T8", "NK", "Plasma", "BMem", "BIN", "MonoC", "MonoNC", "DC"]
METHOD_ORDER = ["scfm", "mv_susie", "susie", "case"]
if os.environ.get("WITH_CAFEH") == "1":   # exploratory 5-method variant; CAFEH stays dropped from the manuscript
    METHOD_ORDER.append("cafeh")


def read_cell_types(gene):
    f = f"{GENOTYPE_DIR}/{gene}/{gene}.cell_types.txt"
    if not os.path.exists(f):
        return None
    with open(f) as fh:
        line = fh.read().strip()
    return line.split("\t") if line else []


# ---------------- scFM ----------------
def scfm_counts(genes):
    memb = pd.read_csv(MEMB_TSV, sep="\t")
    memb = memb[memb["gene"].isin(genes)]
    missing = sorted(set(genes) - set(memb["gene"]))
    m_cols = [f"m_{ct}" for ct in CT_ORDER]
    long = (memb.groupby("gene")[m_cols].sum().reset_index()
                .melt(id_vars="gene", var_name="cell_type", value_name="n_effects"))
    long["cell_type"] = long["cell_type"].str.replace("m_", "", regex=False)
    long["n_effects"] = long["n_effects"].astype(int)
    return long, missing, {"effects_in_universe": int(memb.shape[0])}


# ---------------- mvSuSiE ----------------
def mvsusie_counts(genes):
    rows, missing, n_cs_total = [], [], 0
    for g in genes:
        f = f"{MVSUSIE_DIR}/{g}.mvsusie.res.cs_lfsr.tsv"
        if not os.path.exists(f):
            # the lfsr file is written only when the gene has a credible set
            if not os.path.exists(f"{MVSUSIE_DIR}/{g}.mvsusie.done"):
                missing.append(g)
            continue
        df = pd.read_csv(f, sep="\t")
        n_cs_total += df.shape[0]
        cts = [c for c in df.columns if c not in ("gene", "CS")]
        for ct in cts:
            rows.append({"gene": g, "cell_type": ct,
                         "n_effects": int((df[ct] <= LFSR_THRESHOLD).sum())})
    return pd.DataFrame(rows), missing, {"credible_sets_read": n_cs_total}


# ---------------- SuSiE ----------------
def susie_counts(genes):
    rows, missing = [], []
    for g in genes:
        cts = read_cell_types(g)
        if not cts:
            missing.append(g)
            continue
        for k, ct in enumerate(cts):
            f = f"{SUSIE_DIR}/{g}.susie.res.cs.size.celltype{k}.tsv"
            if not os.path.exists(f):
                missing.append(g)
                continue
            n = 0
            if os.path.getsize(f) > 0:
                with open(f) as fh:
                    n = sum(1 for line in fh if line.strip())
            rows.append({"gene": g, "cell_type": ct, "n_effects": n})
    return pd.DataFrame(rows), sorted(set(missing)), {}


# ---------------- CASE ----------------
def case_counts(genes):
    rows, missing = [], []
    n_signals_counted, n_signals_meta, meta_mismatch = 0, 0, []
    for g in genes:
        f = f"{CASE_DIR}/{g}.case.cs_ct.tsv"
        if not os.path.exists(f):
            missing.append(g)
            continue
        df = pd.read_csv(f, sep="\t")
        pairs = df[["signal", "cell_type"]].drop_duplicates()
        n_sig = int(df["signal"].nunique())
        n_signals_counted += n_sig
        meta_f = f"{CASE_DIR}/{g}.case.meta.tsv"
        if os.path.exists(meta_f):
            meta = pd.read_csv(meta_f, sep="\t")
            m = int(meta["n_signals"].iloc[0])
            n_signals_meta += m
            if m != n_sig:
                meta_mismatch.append((g, n_sig, m))
        cts = read_cell_types(g) or sorted(df["cell_type"].unique())
        per_ct = pairs.groupby("cell_type").size()
        for ct in cts:
            rows.append({"gene": g, "cell_type": ct,
                         "n_effects": int(per_ct.get(ct, 0))})
    extra = {"signals_counted": n_signals_counted,
             "signals_in_meta": n_signals_meta,
             "meta_mismatch_genes": meta_mismatch}
    return pd.DataFrame(rows), missing, extra


# ---------------- CAFEH (exploratory, 2026-10-06) ----------------
def cafeh_counts(genes):
    """<gene>.cafeh.cs_ct.tsv from run_cafeh_activity.py: one row per (purity-pass
    component, cell type) with CAFEH's activity probability; a pair counts when
    active == 1 (p_active > 0.5, CAFEH's summary_table convention)."""
    rows, missing = [], []
    for g in genes:
        f = f"{CAFEH_DIR}/{g}.cafeh.cs_ct.tsv"
        if not os.path.exists(f):
            missing.append(g)
            continue
        df = pd.read_csv(f, sep="\t")
        cts = read_cell_types(g) or []
        per_ct = df[df["active"] == 1].groupby("cell_type").size() if len(df) else {}
        for ct in cts:
            rows.append({"gene": g, "cell_type": ct, "n_effects": int(per_ct.get(ct, 0))})
    return pd.DataFrame(rows, columns=["gene", "cell_type", "n_effects"]), missing, {}


def zero_rows(genes, method):
    """0 rows for universe genes a method has no rows for (not called by it).
    scFM rows carry all nine cell types, the others the gene's own."""
    rows = []
    for g in genes:
        cts = CT_ORDER if method == "scfm" else (read_cell_types(g) or [])
        rows += [{"gene": g, "cell_type": ct, "n_effects": 0} for ct in cts]
    return pd.DataFrame(rows, columns=["gene", "cell_type", "n_effects"])


def main():
    universe = sys.argv[1] if len(sys.argv) > 1 else UNIVERSE_DEFAULT
    out_dir  = sys.argv[2] if len(sys.argv) > 2 else OUT_DIR_DEFAULT
    suffix   = f"_{sys.argv[3]}" if len(sys.argv) > 3 else ""
    with open(universe) as fh:
        genes = [g.strip() for g in fh if g.strip() and not g.startswith("gene")]
    print(f"Universe: {universe}\n  {len(genes):,} genes")

    funcs = {"scfm": scfm_counts, "mv_susie": mvsusie_counts,
             "susie": susie_counts, "case": case_counts, "cafeh": cafeh_counts}
    longs = []
    for method in METHOD_ORDER:
        long, missing, extra = funcs[method](genes)
        absent = sorted(set(genes) - set(long["gene"])) if len(long) else sorted(genes)
        long = pd.concat([long, zero_rows(absent, method)], ignore_index=True)
        long["method"] = method
        longs.append(long)
        print(f"\n[{method}] rows={len(long):,} total_effects={int(long['n_effects'].sum()):,}"
              f" genes_with_file={long['gene'].nunique() - len(absent):,} missing_file_genes={len(missing)}"
              f" zero_filled_genes={len(absent)}")
        if missing:
            print(f"  first missing: {missing[:5]}")
        for k, v in extra.items():
            print(f"  {k}: {v if not isinstance(v, list) else (len(v), v[:5])}")

    per_gene = pd.concat(longs, ignore_index=True)[["gene", "method", "cell_type", "n_effects"]]
    os.makedirs(out_dir, exist_ok=True)
    out_pg = os.path.join(out_dir, f"cs_per_gene_by_celltype_4methods{suffix}.tsv")
    per_gene.to_csv(out_pg, sep="\t", index=False)
    print(f"\nWrote {out_pg}  ({len(per_gene):,} rows)")

    summary = (per_gene.groupby(["method", "cell_type"])
                       .agg(n_effects=("n_effects", "sum"),
                            n_genes_tested=("gene", "nunique"),
                            n_genes_with_effect=("n_effects", lambda s: int((s > 0).sum())))
                       .reset_index())
    summary["method"]    = pd.Categorical(summary["method"], METHOD_ORDER, ordered=True)
    summary["cell_type"] = pd.Categorical(summary["cell_type"], CT_ORDER, ordered=True)
    summary = summary.sort_values(["method", "cell_type"]).reset_index(drop=True)
    out_sum = os.path.join(out_dir, f"cs_count_by_celltype_4methods{suffix}.tsv")
    summary.to_csv(out_sum, sep="\t", index=False)
    print(f"Wrote {out_sum}\n")
    wide = summary.pivot(index="cell_type", columns="method", values="n_effects")[METHOD_ORDER]
    print(wide.to_string())


if __name__ == "__main__":
    main()
