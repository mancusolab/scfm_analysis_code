"""Five-method eGene counts and per-eGene credible-set counts (2026-10-10, user
request): SuSiE, CAFEH, mvSuSiE, CASE, scFM on the OneK1K data.

CAFEH and CASE sit outside the main real-data analysis (sim CS FDR; MASTER §1
change-of-plan blocks). This table feeds a standalone two-panel figure that
shows how far they diverge from the three main methods on eGene discovery
and on the number of credible sets per eGene. Nothing canonical is rewritten.

eGene rule (call_egenes.py): a gene is an eGene iff its CS file has >= 1 row.
  scfm    : 01_run_methods/output/scfm_nopcf_all/s0/<ID>.check_null.cs.tsv  (header)
  mvsusie : <genotype>/<ID>/<ID>.mvsusie.rerun_2026_04.res.cs.pip.r.tsv     (no header)
  susie   : <genotype>/<ID>/<ID>.susie.refine.rerun_2026_04.res.cs.pip.tsv  (no header)
  case    : 01_run_methods/output/case/<ID>.case.res.cs.pip.tsv             (no header)
  cafeh   : <genotype>/<ID>/<ID>.cafeh.rerun_2026_04.res.cs.pip.tsv         (no header)
The first four lists are read from the CASE-era draft tree (with_case/04_egenes);
CAFEH is recalled here with the same rule and checked against the 2026-05
list 04_egenes/output/egenes_cafeh.txt (3,500).

Credible-set count per eGene (within-method universe = the method's own eGenes):
  scfm, mvsusie, case, cafeh : distinct SNP-sets per gene file
                               (_distinct_snpset_count, Figure 4D rule)
  susie                      : per-cell-type sets of <ID>.susie.pruned_2.res.cs.celltype<k>.tsv
                               merged into signals (shared SNP or lead |r| >= 0.5),
                               the rule agreed for F2 of feedback_2026-10-04
                               (experiments/perm_null/scripts/cs_counts.py).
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
sys.path.insert(0, f"{RD}/08_method_comparison/scripts")
from cs_counts import scfm_count, nohead_count, susie_signal_count  # noqa: E402

GENOTYPE_DIR = "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype"
SCFM_CS_DIR = os.environ.get("SCFM_CS_DIR", f"{RD}/01_run_methods/output/scfm_nopcf_all/s0")
CASE_DIR = os.environ.get("CASE_DIR", f"{RD}/01_run_methods/output/case")
EGENE_DIR = os.environ.get("EGENE_DIR", f"{RD}/08_method_comparison/output/with_case/04_egenes")
CAFEH_REF = f"{RD}/04_egenes/output/egenes_cafeh.txt"
OUT_DIR = os.environ.get("OUT_DIR", f"{RD}/08_method_comparison/output/five_methods")
MAX_NCS = int(os.environ.get("MAX_NCS", "10"))

# Chronological order (MASTER §9.2 Decision 2026-10-09); the R side re-orders
# from sim/_style/method_palette.R, this only fixes the CSV row order.
METHODS = ["susie", "cafeh", "mvsusie", "case", "scfm"]


def cafeh_path(g):
    return f"{GENOTYPE_DIR}/{g}/{g}.cafeh.rerun_2026_04.res.cs.pip.tsv"


def universe():
    return sorted(d for d in os.listdir(GENOTYPE_DIR)
                  if d.startswith("ENSG") and os.path.isdir(f"{GENOTYPE_DIR}/{d}"))


def has_rows(path):
    if not os.path.exists(path):
        return False
    with open(path) as fh:
        return any(line.strip() for line in fh)


def read_list(path):
    with open(path) as fh:
        return [g.strip() for g in fh if g.strip()]


def count_fn(method):
    if method == "scfm":
        return lambda g: scfm_count(f"{SCFM_CS_DIR}/{g}.check_null.cs.tsv")
    if method == "mvsusie":
        return lambda g: nohead_count(f"{GENOTYPE_DIR}/{g}/{g}.mvsusie.rerun_2026_04.res.cs.pip.r.tsv")
    if method == "case":
        return lambda g: nohead_count(f"{CASE_DIR}/{g}.case.res.cs.pip.tsv")
    if method == "cafeh":
        return lambda g: nohead_count(cafeh_path(g))
    if method == "susie":
        def f(g):
            s = susie_signal_count(f"{GENOTYPE_DIR}/{g}", g)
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
    ref = set(read_list(CAFEH_REF)) if os.path.exists(CAFEH_REF) else None
    if ref is not None:
        new = set(egenes["cafeh"])
        print(f"CAFEH eGenes: recalled {len(new):,}, 2026-05 list {len(ref):,}, "
              f"only-new {len(new - ref)}, only-old {len(ref - new)}")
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
        print(f"  zero sets          : {n_zero}   (SuSiE: eGene under refine.rerun_2026_04, "
              f"no pruned_2 per-cell-type set)" if m == "susie" else f"  zero sets          : {n_zero}")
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
