"""Five-method eGene counts and per-eGene credible-set counts: SuSiE, CAFEH,
mvSuSiE, CASE, scFM on the OneK1K data (fits on the corrected expression
residuals, 01_run_methods/output/<method>/).

CAFEH and CASE sit outside the main real-data analysis (sim CS FDR; MASTER §1
change-of-plan blocks). This table feeds the supplementary eGenes-per-method
figure and a two-panel figure with the number of credible sets per eGene.

eGene rule (call_egenes.py): a gene is an eGene iff its CS file has >= 1 row.
  scfm    : scfm/<ID>.check_null.cs.tsv            (header)
  mvsusie : mvsusie/<ID>.mvsusie.res.cs.pip.tsv    (no header)
  susie   : susie/<ID>.susie.res.cs.pip.tsv        (no header)
  case    : case/<ID>.case.res.cs.pip.tsv          (no header)
  cafeh   : cafeh/<ID>.cafeh.cs.tsv                (header)
The first four lists are read from 02_egenes/output/ (call_egenes.py); CAFEH
is called here with the same rule and written to <OUT_DIR>/egenes_cafeh.txt.

Credible-set count per eGene (within-method universe = the method's own eGenes):
  scfm, mvsusie, case, cafeh : distinct SNP-sets per gene file
                               (_distinct_snpset_count, Figure 4D rule)
  susie                      : per-cell-type sets of susie/<ID>.susie.res.cs.celltype<k>.tsv
                               merged into signals (shared SNP or lead |r| >= 0.5;
                               experiments/perm_null/scripts/cs_counts.py).
Genes with more than MAX_NCS sets are kept in the per-gene table and dropped
from the 1..MAX_NCS bins (CASE has no effect cap).

Outputs (OUT_DIR):
  egene_summary_5methods.csv          method, egene_count
  cs_count_per_egene_5methods.tsv     method, gene, n_cs   (n_cs = -1 when the
                                      source file is absent)
  cs_count_per_egene_5methods_summary.csv  method, n_cs (1..MAX_NCS), n_genes
"""
import os
import sys

import pandas as pd

V2 = "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
RD = f"{V2}/real_data"
sys.path.insert(0, f"{RD}/experiments/perm_null/scripts")
sys.path.insert(0, f"{RD}/06_method_comparison/scripts")
from cs_counts import scfm_count, nohead_count, susie_signal_count, _read  # noqa: E402
from aggregate_cs_count_per_egene import _distinct_snpset_count  # noqa: E402

FITS = f"{RD}/01_run_methods/output"
# Inputs only (cell types, genotype residuals for the SuSiE lead-SNP correlation).
INPUT_ROOT = os.environ.get("SCFM_INPUT_ROOT", f"{RD}/00_preprocessing/output/inputs_corrected")
GENE_LIST = f"{RD}/00_preprocessing/output/genes_all.txt"
SCFM_CS_DIR = os.environ.get("SCFM_CS_DIR", f"{FITS}/scfm")
SUSIE_DIR = os.environ.get("SUSIE_DIR", f"{FITS}/susie")
MVSUSIE_DIR = os.environ.get("MVSUSIE_DIR", f"{FITS}/mvsusie")
CASE_DIR = os.environ.get("CASE_DIR", f"{FITS}/case")
CAFEH_DIR = os.environ.get("CAFEH_DIR", f"{FITS}/cafeh")
EGENE_DIR = os.environ.get("EGENE_DIR", f"{RD}/02_egenes/output")
for _p in (SCFM_CS_DIR, SUSIE_DIR, MVSUSIE_DIR, CASE_DIR, CAFEH_DIR, EGENE_DIR):
    if "_archive" in _p or "scfm_analysis/real_data/genotype" in _p:
        raise SystemExit(f"result folder not allowed: {_p}")
OUT_DIR = os.environ.get("OUT_DIR", f"{RD}/06_method_comparison/output/five_methods")
MAX_NCS = int(os.environ.get("MAX_NCS", "10"))

# Chronological order; the R side re-orders
# from sim/_style/method_palette.R, this only fixes the CSV row order.
METHODS = ["susie", "cafeh", "mvsusie", "case", "scfm"]


def cafeh_path(g):
    return f"{CAFEH_DIR}/{g}.cafeh.cs.tsv"


def universe():
    with open(GENE_LIST) as fh:
        return sorted(g.strip() for g in fh if g.strip())


def has_rows(path):
    """True when the file has at least one row under its header line."""
    if not os.path.exists(path):
        return False
    with open(path) as fh:
        return sum(1 for line in fh if line.strip()) > 1


def cafeh_count(g):
    df = _read(cafeh_path(g))
    return None if df is None else _distinct_snpset_count(df, "CSIndex", "SNPIndex")


def read_list(path):
    with open(path) as fh:
        return [g.strip() for g in fh if g.strip()]


def count_fn(method):
    if method == "scfm":
        return lambda g: scfm_count(f"{SCFM_CS_DIR}/{g}.check_null.cs.tsv")
    if method == "mvsusie":
        return lambda g: nohead_count(f"{MVSUSIE_DIR}/{g}.mvsusie.res.cs.pip.tsv")
    if method == "case":
        return lambda g: nohead_count(f"{CASE_DIR}/{g}.case.res.cs.pip.tsv")
    if method == "cafeh":
        return cafeh_count
    if method == "susie":
        def f(g):
            s = susie_signal_count(f"{INPUT_ROOT}/{g}", g, cs_dir=SUSIE_DIR, cs_tag="susie")
            return None if s is None else s["n_signal"]
        return f
    raise ValueError(method)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    # --- eGene lists -------------------------------------------------------
    egenes = {m: read_list(f"{EGENE_DIR}/egenes_{m}.txt") for m in ("scfm", "mvsusie", "susie", "case")}
    genes = universe()
    n_cafeh_files = sum(os.path.exists(cafeh_path(g)) for g in genes)
    egenes["cafeh"] = sorted(g for g in genes if has_rows(cafeh_path(g)))
    print(f"universe {len(genes):,} genes; CAFEH CS files present {n_cafeh_files:,}")
    with open(f"{OUT_DIR}/egenes_cafeh.txt", "w") as fh:
        fh.write("\n".join(egenes["cafeh"]) + "\n")

    pd.DataFrame({"method": METHODS, "egene_count": [len(egenes[m]) for m in METHODS]}) \
        .to_csv(f"{OUT_DIR}/egene_summary_5methods.csv", index=False)
    for m in METHODS:
        print(f"  {m:8s} eGenes {len(egenes[m]):>5,}")

    # --- credible sets per eGene --------------------------------------------
    rows = []
    for m in METHODS:
        fn = count_fn(m)
        n_missing = n_zero = n_over = 0
        print(f"\n[{m}] counting over {len(egenes[m]):,} eGenes", flush=True)
        for i, g in enumerate(egenes[m], 1):
            n = fn(g)
            if n is None:
                n_missing += 1
                n = -1
            elif n == 0:
                n_zero += 1
            elif n > MAX_NCS:
                n_over += 1
            rows.append({"method": m, "gene": g, "n_cs": int(n)})
            if i % 500 == 0:
                print(f"  {i}/{len(egenes[m])}", flush=True)
        print(f"  source file absent : {n_missing}")
        print(f"  zero sets          : {n_zero}")
        print(f"  > {MAX_NCS} sets         : {n_over}")

    per_gene = pd.DataFrame(rows)
    per_gene.to_csv(f"{OUT_DIR}/cs_count_per_egene_5methods.tsv", sep="\t", index=False)

    valid = per_gene[(per_gene["n_cs"] >= 1) & (per_gene["n_cs"] <= MAX_NCS)]
    summary = valid.groupby(["method", "n_cs"]).size().rename("n_genes")
    idx = pd.MultiIndex.from_product([METHODS, range(1, MAX_NCS + 1)], names=["method", "n_cs"])
    summary = summary.reindex(idx, fill_value=0).reset_index()
    summary.to_csv(f"{OUT_DIR}/cs_count_per_egene_5methods_summary.csv", index=False)

    print("\nmean sets per eGene (genes with >= 1 set):")
    ok = per_gene[per_gene["n_cs"] >= 1]
    print(ok.groupby("method")["n_cs"].agg(["mean", "max", "count"]).reindex(METHODS).round(2).to_string())
    print(f"\nwrote {OUT_DIR}/")


if __name__ == "__main__":
    main()
