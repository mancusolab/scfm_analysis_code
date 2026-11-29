"""Average maximum PIP per eGene, per method (advisor feedback 2026-10-04:
proposed replacement of Figure 4B "Freq. PIP > 0.9"; standalone for now).

Per eGene, the maximum PIP over every SNP of every credible set of the gene
(= the maximum over the gene's signals of each signal's lead PIP); the panel
value is the mean over the method's eGenes with a normal 95% interval.

Same files, eGene rule (>= 1 non-empty CS) and PIP column per method as
aggregate_3panel.py, so the bar is a like-for-like replacement of panel B:
  scFM     pip_all of <gene>.check_null.cs.tsv (scfm_nopcf_all/s0)
  mvSuSiE  pip of the rerun_2026_04 file
  SuSiE    per-cell-type pip_all, so the maximum is also over cell types
  CASE     pip_max (maximum over cell types)
scFM's pip_all in the no-pcf run carries a ~9/M floor from the null effects
(memory project_scfm_nopcf_pip_all_null_mass); the summary therefore also has a
`scfm_pip_cs` row (PIP over the effects that form a credible set) as a check.
It is not a plotted method.

Usage: python aggregate_max_pip_per_egene.py [universe.txt tag]
  Without arguments every gene is a candidate and each method averages over its
  own eGenes. With a gene list (one gene per line) the average is restricted to
  that list — e.g. the 4-way consensus eGenes (2,479), user request 2026-10-06 —
  and the outputs carry `_<tag>`.

Outputs (OUT_DIR, default real_data/08_method_comparison/output/):
  max_pip_per_egene[_<tag>].tsv   method, gene, max_pip
  max_pip_summary[_<tag>].csv     method, n_egenes, avg_max_pip, se, lower, upper,
                                  median_max_pip, frac_max_pip_gt_0.9
"""
import csv
import os
import statistics
import sys

from aggregate_3panel import METHODS, OUT_DIR, gene_universe, mean_se_ci, read_cs_rows

SCFM_PIP_CS_COL = 6


def max_pip(rows, pip_col):
    vals = []
    for r in rows:
        try:
            vals.append(float(r[pip_col]))
        except (IndexError, ValueError):
            pass
    return max(vals) if vals else None


def main():
    suffix = ""
    if len(sys.argv) > 2:
        with open(sys.argv[1]) as fh:
            genes = sorted(g.strip() for g in fh if g.strip() and not g.startswith("gene"))
        suffix = f"_{sys.argv[2]}"
    else:
        genes = gene_universe()
    print(f"Universe: {len(genes)} genes{' (' + sys.argv[1] + ')' if suffix else ''}")
    per_gene = {}
    for method, path_tpl, has_header, _, pip_col in METHODS:
        for g in genes:
            rows = read_cs_rows(path_tpl.format(gene=g), has_header)
            if not rows:
                continue
            m = max_pip(rows, pip_col)
            if m is not None:
                per_gene.setdefault(method, []).append((g, m))
            if method == "scfm":
                m_cs = max_pip(rows, SCFM_PIP_CS_COL)
                if m_cs is not None:
                    per_gene.setdefault("scfm_pip_cs", []).append((g, m_cs))

    os.makedirs(OUT_DIR, exist_ok=True)
    with open(os.path.join(OUT_DIR, f"max_pip_per_egene{suffix}.tsv"), "w") as fh:
        fh.write("method\tgene\tmax_pip\n")
        for method, rows in per_gene.items():
            for g, m in rows:
                fh.write(f"{method}\t{g}\t{m:.6g}\n")
    with open(os.path.join(OUT_DIR, f"max_pip_summary{suffix}.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["method", "n_egenes", "avg_max_pip", "se", "lower", "upper",
                    "median_max_pip", "frac_max_pip_gt_0.9"])
        for method, rows in per_gene.items():
            vals = [m for _, m in rows]
            mean, se, lo, hi = mean_se_ci(vals)
            frac = sum(v > 0.9 for v in vals) / len(vals)
            w.writerow([method, len(vals), mean, se, lo, hi, statistics.median(vals), frac])
            print(f"  {method:12s} egenes={len(vals):>5d}  avg_max_pip={mean:.4f} [{lo:.4f}, {hi:.4f}]"
                  f"  median={statistics.median(vals):.4f}  max_pip>0.9 in {100 * frac:.1f}% of eGenes")
    print(f"  wrote {OUT_DIR}/max_pip_per_egene{suffix}.tsv and max_pip_summary{suffix}.csv")


if __name__ == "__main__":
    main()
