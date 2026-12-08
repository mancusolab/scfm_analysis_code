"""Per-eGene credible-set count for scFM, mvSuSiE and CASE (CASE added 2026-09-29).

For each method, walk the per-gene CS file, count distinct CSs, then bin
into 1..10. Universe = each method's own eGene list (within-method
denominator), so by construction every gene has ≥1 CS.

Sources:
  scfm    : scfm_nopcf_all/s0/<ID>.check_null.cs.tsv  (header; CSIndex col)
  mvsusie : 01_run_methods/output/mvsusie/<ID>.mvsusie.res.cs.pip.tsv  (no header; CS col 2 = "L1", ...)
  case    : 01_run_methods/output/case/<ID>.case.res.cs.pip.tsv  (no header; CS col 2 = merged signal id)
            CASE has no cap on the number of effects, so n_cs can exceed MAX_NCS;
            those genes are dropped from the 1..10 bins and counted in the log.

Output: real_data/08_method_comparison/output/cs_count_per_egene_summary.csv
  cols: method, n_cs, n_genes  (n_cs ∈ 1..10, integer)
"""

import os
import sys
import pandas as pd

# EGENE_DIR / SCFM_CS_DIR / OUT_DIR overridable from the environment for
# side-by-side runs (prior-shrinkage exploration 2026-09-21); defaults = canonical.
EGENE_DIR    = os.environ.get("EGENE_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/04_egenes/output")
GENOTYPE_DIR = "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype"
SCFM_CS_DIR  = os.environ.get("SCFM_CS_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/scfm")
MVSUSIE_DIR  = os.environ.get("MVSUSIE_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/mvsusie")
CASE_DIR     = os.environ.get("CASE_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/case")
OUT_DIR      = os.environ.get("OUT_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/08_method_comparison/output")
OUT_CSV      = f"{OUT_DIR}/cs_count_per_egene_summary.csv"
OUT_PER_GENE = f"{OUT_DIR}/cs_count_per_egene.tsv"

MAX_NCS = 10


def _distinct_snpset_count(df, cs_col, snp_col):
    """Count credible sets after collapsing those with identical SNP-set membership.

    scFM's IBSS occasionally produces multiple effect modules that converge on
    the same logical CS (same SNP-set, e.g. all 10 effects locked onto one
    singleton SNP). These are L=10 redundancy artifacts, not distinct signals;
    `check_null=0` and `pcf=0.8 max_diag` don't deduplicate them. Count by
    distinct frozenset(SNPIndex) per CS instead of by CSIndex.nunique().
    """
    if len(df) == 0:
        return 0
    snpsets = df.groupby(cs_col)[snp_col].apply(lambda s: frozenset(s))
    return int(snpsets.nunique())


def count_scfm(gene):
    f = f"{SCFM_CS_DIR}/{gene}.check_null.cs.tsv"
    if not os.path.exists(f) or os.path.getsize(f) == 0:
        return 0
    df = pd.read_csv(f, sep="\t")
    return _distinct_snpset_count(df, "CSIndex", "SNPIndex")


def count_mvsusie(gene):
    f = f"{MVSUSIE_DIR}/{gene}.mvsusie.res.cs.pip.tsv"
    if not os.path.exists(f) or os.path.getsize(f) == 0:
        return 0
    # 4 cols, no header: gene, CS, SNPIndex, PIP
    df = pd.read_csv(f, sep="\t", header=None, names=["gene", "CS", "SNPIndex", "PIP"])
    return _distinct_snpset_count(df, "CS", "SNPIndex")


def count_case(gene):
    f = f"{CASE_DIR}/{gene}.case.res.cs.pip.tsv"
    if not os.path.exists(f) or os.path.getsize(f) == 0:
        return 0
    # 4 cols, no header: gene, CS (signal id), SNPIndex, pip_max
    df = pd.read_csv(f, sep="\t", header=None, names=["gene", "CS", "SNPIndex", "PIP"])
    return _distinct_snpset_count(df, "CS", "SNPIndex")


def process(method, gene_list_path, counter):
    with open(gene_list_path) as fh:
        genes = [g.strip() for g in fh if g.strip()]
    print(f"\n[{method}] eGenes: {len(genes):,}")
    rows = []
    n_zero = 0
    n_over = 0
    for i, g in enumerate(genes, 1):
        n = counter(g)
        if n == 0:
            n_zero += 1
        if n > MAX_NCS:
            n_over += 1
        rows.append({"method": method, "gene": g, "n_cs": n})
        if i % 500 == 0:
            print(f"  {i}/{len(genes)}")
    print(f"  zero-CS genes (sanity, should be 0): {n_zero}")
    print(f"  >MAX_NCS={MAX_NCS} genes              : {n_over}")
    return rows


def main():
    rows = []
    rows += process("scfm",    f"{EGENE_DIR}/egenes_scfm.txt",    count_scfm)
    rows += process("mvsusie", f"{EGENE_DIR}/egenes_mvsusie.txt", count_mvsusie)
    rows += process("case",    f"{EGENE_DIR}/egenes_case.txt",    count_case)

    per_gene = pd.DataFrame(rows)
    os.makedirs(OUT_DIR, exist_ok=True)
    per_gene.to_csv(OUT_PER_GENE, sep="\t", index=False)
    print(f"\nWrote {OUT_PER_GENE}  ({len(per_gene):,} rows)")

    # Bin into 1..MAX_NCS (drop zero-CS genes — should not exist among eGenes)
    valid = per_gene[(per_gene["n_cs"] >= 1) & (per_gene["n_cs"] <= MAX_NCS)].copy()
    summary = (valid.groupby(["method", "n_cs"]).size()
                    .rename("n_genes").reset_index())

    # Ensure 1..MAX_NCS rows exist for both methods (fill missing with 0)
    full_idx = pd.MultiIndex.from_product(
        [["scfm", "mvsusie", "case"], range(1, MAX_NCS + 1)],
        names=["method", "n_cs"]
    )
    summary = (summary.set_index(["method", "n_cs"])
                      .reindex(full_idx, fill_value=0)
                      .reset_index())

    summary.to_csv(OUT_CSV, index=False)
    print(f"\nWrote {OUT_CSV}\n")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
