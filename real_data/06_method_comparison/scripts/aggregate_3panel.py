"""Aggregate per-method summaries for the 3-panel comparison figure.

Panels:
  A. Number of eGenes (per-method count, ≥1 non-empty CS rule)
  B. Mean per-gene frequency of SNPs with pip_all > 0.9, averaged over the
     method's eGenes
  C. Mean per-gene credible-set size (rows per CS), averaged over the
     method's eGenes. **For SuSiE only**, the per-gene size is computed from
     the per-cell-type size files of the unified rerun
     (`<gene>.susie.res.cs.size.celltype<j>.tsv`): mean credible set size
     within each cell type, then the mean over the cell types that have a
     credible set (the rule of the legacy `avg_cs_size_summary.tsv`). This
     is needed because the stacked SuSiE file puts credible sets of several
     cell types under one CSIndex.

Per-method CS file formats and PIP/CSIndex columns (0-indexed):

  scfm    : scfm/<gene>.check_null.cs.tsv
            HEADER: gene_id, SNPIndex, alpha, c_alpha, CSIndex, pip_all, pip_cs
            csi_col=4, pip_col=5
  mvsusie : 01_run_methods/output/mvsusie/<gene>.mvsusie.res.cs.pip.tsv
            NO HEADER: gene, L_index, SNPIndex, pip
            csi_col=1, pip_col=3
  case    : 01_run_methods/output/case/<gene>.case.res.cs.pip.tsv   (added 2026-09-29)
            NO HEADER: gene, signal_index, SNPIndex, pip_max
            csi_col=1, pip_col=3   (one CS = distinct SNPs of one merged signal)
  susie   : susie/<gene>.susie.res.cs.pip.tsv
            NO HEADER: gene, CSIndex, SNPIndex, alpha, NA, pip_all, pip_cs
            (pip_all = maximum PIP across cell types, user decision 2026-11-09)
            csi_col=1, pip_col=5

Outputs (CSVs, one row per method):
  output/egene_summary.csv          — method, egene_count
  output/pip_frequency_summary.csv  — method, avg_pip_freq
  output/cs_size_summary.csv        — method, avg_cs_size
"""

import csv
import math
import os

GENOTYPE_DIR = "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype"
# SCFM_CS_DIR / OUT_DIR overridable from the environment for side-by-side runs
# (prior-shrinkage exploration 2026-09-21); defaults = canonical.
SCFM_CS_DIR  = os.environ.get("SCFM_CS_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/scfm")
# SuSiE: unified rerun of 2026-11-09 (one susieR fit per gene writes stacked
# and per-cell-type credible sets and PIPs; docs/real_data_stage01_unified_rerun.md).
SUSIE_DIR    = os.environ.get("SUSIE_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/susie")
MVSUSIE_DIR  = os.environ.get("MVSUSIE_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/mvsusie")
CASE_DIR     = os.environ.get("CASE_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/case")
OUT_DIR      = os.environ.get("OUT_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/06_method_comparison/output")

METHODS = [
    ("scfm",    f"{SCFM_CS_DIR}/{{gene}}.check_null.cs.tsv",                                True,  4, 5),
    ("mvsusie", f"{MVSUSIE_DIR}/{{gene}}.mvsusie.res.cs.pip.tsv", False, 1, 3),
    ("susie",   f"{SUSIE_DIR}/{{gene}}.susie.res.cs.pip.tsv", False, 1, 5),
    ("case",    f"{CASE_DIR}/{{gene}}.case.res.cs.pip.tsv",                                    False, 1, 3),
]


def gene_universe():
    return sorted(d for d in os.listdir(GENOTYPE_DIR)
                  if d.startswith("ENSG")
                  and os.path.isdir(os.path.join(GENOTYPE_DIR, d)))


def read_cs_rows(path: str, has_header: bool):
    """Return a list of split rows; empty list if file missing or has no data rows."""
    if not os.path.exists(path):
        return []
    rows = []
    with open(path) as fh:
        if has_header:
            fh.readline()
        for line in fh:
            line = line.rstrip("\n")
            if line:
                rows.append(line.split("\t"))
    return rows


def per_gene_stats(rows, csi_col, pip_col):
    """(n_total, n_high_pip, n_distinct_cs)."""
    n_total = len(rows)
    n_high_pip = 0
    cs_ids = set()
    for r in rows:
        if len(r) <= max(csi_col, pip_col):
            continue
        cs_ids.add(r[csi_col])
        try:
            if float(r[pip_col]) > 0.9:
                n_high_pip += 1
        except ValueError:
            pass
    return n_total, n_high_pip, len(cs_ids)


def susie_corrected_cs_size(gene: str):
    """Per-gene SuSiE credible set size: mean size within each cell type,
    then the mean over the cell types that have a credible set. Read from
    `<gene>.susie.res.cs.size.celltype<j>.tsv` (gene, CSIndex, size).
    Returns None if no cell type has a credible set."""
    per_ct = []
    j = 0
    while True:
        path = f"{SUSIE_DIR}/{gene}.susie.res.cs.size.celltype{j}.tsv"
        if not os.path.exists(path):
            break
        with open(path) as fh:
            sizes = [float(line.split("\t")[2]) for line in fh if line.strip()]
        if sizes:
            per_ct.append(sum(sizes) / len(sizes))
        j += 1
    return sum(per_ct) / len(per_ct) if per_ct else None


def mean_se_ci(vals):
    """Return (mean, se, lower95, upper95) for a list of values."""
    n = len(vals)
    if n == 0:
        return 0.0, 0.0, 0.0, 0.0
    m = sum(vals) / n
    if n < 2:
        return m, 0.0, m, m
    var = sum((x - m) ** 2 for x in vals) / (n - 1)
    se = math.sqrt(var / n)
    return m, se, m - 1.96 * se, m + 1.96 * se


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    genes = gene_universe()
    print(f"Universe: {len(genes)} genes")

    egene_rows, pip_rows, cs_rows = [], [], []
    for method, path_tpl, has_header, csi_col, pip_col in METHODS:
        n_egenes = 0
        per_gene_pip_freq = []
        per_gene_cs_size  = []
        for g in genes:
            rows = read_cs_rows(path_tpl.format(gene=g), has_header)
            if not rows:
                continue
            n_total, n_high, n_cs = per_gene_stats(rows, csi_col, pip_col)
            if n_total == 0 or n_cs == 0:
                continue
            n_egenes += 1
            per_gene_pip_freq.append(n_high / n_total)

            if method == "susie":
                corrected = susie_corrected_cs_size(g)
                if corrected is not None:
                    per_gene_cs_size.append(corrected)
            else:
                per_gene_cs_size.append(n_total / n_cs)

        m_pip, se_pip, lo_pip, hi_pip = mean_se_ci(per_gene_pip_freq)
        m_cs,  se_cs,  lo_cs,  hi_cs  = mean_se_ci(per_gene_cs_size)
        susie_note = (f" (cs_size from {len(per_gene_cs_size)}/{n_egenes} genes; mean over cell types)"
                      if method == "susie" else "")
        print(f"  {method:8s}  egenes={n_egenes:>5d}  "
              f"avg_pip>0.9={m_pip:.4f}±{1.96*se_pip:.4f}  "
              f"avg_cs_size={m_cs:.3f}±{1.96*se_cs:.3f}{susie_note}")
        egene_rows.append((method, n_egenes))
        pip_rows.append((method, m_pip, se_pip, lo_pip, hi_pip))
        cs_rows.append((method, m_cs, se_cs, lo_cs, hi_cs))

    def write_csv(name, header, rows):
        path = os.path.join(OUT_DIR, name)
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(header)
            w.writerows(rows)
        print(f"  wrote {path}")

    write_csv("egene_summary.csv",
              ["method", "egene_count"], egene_rows)
    write_csv("pip_frequency_summary.csv",
              ["method", "avg_pip_freq", "se", "lower", "upper"], pip_rows)
    write_csv("cs_size_summary.csv",
              ["method", "avg_cs_size",  "se", "lower", "upper"], cs_rows)


if __name__ == "__main__":
    main()
