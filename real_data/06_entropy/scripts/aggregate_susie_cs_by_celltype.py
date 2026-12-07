"""Per-cell-type SuSiE CS counts over the scFM eGene universe.

For each scFM eGene (egenes_scfm.txt, 3,139), read the per-gene
`<gene>.cell_types.txt` to map celltype0..K-1 → CT name, then count rows
in `susie/<gene>.susie.res.cs.size.celltypeK.tsv` (one row per CS;
unified rerun of 2026-11-09). EGENES_SCFM / OUT_DIR / SUSIE_DIR overridable
from the environment.
Sum per CT across genes.

The pruned_2 per-CT files come from `run_susie_celltype_cs.R`, which
calls `susie(X, y_col, L=10, refine=TRUE, ...)` — the same SuSiE call as
the joint `run_susie_with_refine.R` (rerun_2026_04). Per-CT CS counts
are therefore numerically consistent with the SuSiE method that defines
egenes_susie.txt; the only difference is the per-CT output keeps the
celltype label that the joint output drops.

Outputs in real_data/06_entropy/output/:
  susie_cs_count_by_celltype.tsv   one row per CT (9 OneK1K CTs)
    cols: cell_type, n_egenes_tested, n_egenes_with_cs, n_cs
  susie_cs_per_gene_by_celltype.tsv  long, per (gene, CT)
    cols: gene, cell_type, n_cs
"""

import os
import pandas as pd

V2_ROOT       = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data"
GENOTYPE_DIR  = "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype"
EGENES_SCFM   = os.environ.get("EGENES_SCFM", f"{V2_ROOT}/04_egenes/output/egenes_scfm.txt")
OUT_DIR       = os.environ.get("OUT_DIR", f"{V2_ROOT}/06_entropy/output")
SUSIE_DIR     = os.environ.get("SUSIE_DIR", f"{V2_ROOT}/01_run_methods/output/susie")
OUT_SUMMARY   = f"{OUT_DIR}/susie_cs_count_by_celltype.tsv"
OUT_PER_GENE  = f"{OUT_DIR}/susie_cs_per_gene_by_celltype.tsv"

CT_ORDER = ["T4", "T8", "NK", "Plasma", "BMem", "BIN", "MonoC", "MonoNC", "DC"]


def read_cell_types(gene):
    f = f"{GENOTYPE_DIR}/{gene}/{gene}.cell_types.txt"
    if not os.path.exists(f):
        return None
    with open(f) as fh:
        line = fh.read().strip()
    return line.split("\t") if line else []


def count_cs(gene, k):
    """#CS in cell type index k for gene = number of rows in size.celltypeK.tsv."""
    f = f"{SUSIE_DIR}/{gene}.susie.res.cs.size.celltype{k}.tsv"
    if not os.path.exists(f):
        return None  # missing -> upstream rerun needed
    sz = os.path.getsize(f)
    if sz == 0:
        return 0
    n = 0
    with open(f) as fh:
        for line in fh:
            if line.strip():
                n += 1
    return n


def main():
    with open(EGENES_SCFM) as fh:
        genes = [g.strip() for g in fh if g.strip()]
    print(f"scFM eGene universe: {len(genes):,}")

    long_rows = []
    n_missing_ct_file = 0
    n_missing_size_file = 0
    genes_with_missing = []

    for i, g in enumerate(genes, 1):
        cts = read_cell_types(g)
        if cts is None or not cts:
            n_missing_ct_file += 1
            genes_with_missing.append(g)
            continue
        for k, ct in enumerate(cts):
            n_cs = count_cs(g, k)
            if n_cs is None:
                n_missing_size_file += 1
                if g not in genes_with_missing:
                    genes_with_missing.append(g)
                continue
            long_rows.append({"gene": g, "cell_type": ct, "n_cs": n_cs})
        if i % 500 == 0:
            print(f"  processed {i}/{len(genes)}")

    if n_missing_ct_file or n_missing_size_file:
        print(f"\n  WARN missing cell_types.txt files : {n_missing_ct_file}")
        print(f"  WARN missing per-CT size files    : {n_missing_size_file}")
        print(f"  unique genes with any miss        : {len(genes_with_missing)}")
        if genes_with_missing:
            print(f"  first 5: {genes_with_missing[:5]}")

    long_df = pd.DataFrame(long_rows)
    os.makedirs(OUT_DIR, exist_ok=True)
    long_df.to_csv(OUT_PER_GENE, sep="\t", index=False)
    print(f"\nWrote {OUT_PER_GENE}  ({len(long_df):,} rows)")

    summary = (long_df.groupby("cell_type")
                       .agg(n_egenes_tested=("gene", "nunique"),
                            n_egenes_with_cs=("n_cs", lambda s: int((s > 0).sum())),
                            n_cs=("n_cs", "sum"))
                       .reset_index())
    summary["cell_type"] = pd.Categorical(summary["cell_type"], CT_ORDER, ordered=True)
    summary = summary.sort_values("cell_type").reset_index(drop=True)
    summary.to_csv(OUT_SUMMARY, sep="\t", index=False)
    print(f"\nWrote {OUT_SUMMARY}")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
