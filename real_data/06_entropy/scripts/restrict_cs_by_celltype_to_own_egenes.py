"""Per-cell-type fine-mapped-effect counts restricted to each method's OWN eGenes.

Reads the per-(gene, method, cell type) table that
aggregate_cs_by_celltype_4methods.py wrote for the 5-method eGene union
(tag `union5`) and keeps, per method, only the genes in that method's eGene list.
n_effects is unchanged for every kept gene; the step only changes n_genes_tested
(now = the method's eGenes that carry the cell type) and drops the 0 rows of
genes the method never called. The bars are therefore identical to the union
render unless a method reports effects on a gene outside its eGene list — the
script prints that difference per method so the caption can say "identical".

eGene lists (>= 1 non-empty credible set, real_data/04_egenes):
  scFM / mvSuSiE / SuSiE / CASE  04_egenes/output/egenes_{scfm,mvsusie,susie,case}.txt
  CAFEH                          08_method_comparison/output/five_methods/egenes_cafeh.txt
                                 (aggregate_5methods_egenes_cscount.py)

Usage:
  python restrict_cs_by_celltype_to_own_egenes.py [in_tag=union5] [out_tag=own5]

Outputs (real_data/06_entropy/output/):
  cs_per_gene_by_celltype_4methods_<out_tag>.tsv   gene, method, cell_type, n_effects
  cs_count_by_celltype_4methods_<out_tag>.tsv      method, cell_type, n_effects,
                                                   n_genes_tested, n_genes_with_effect
"""

import os
import sys
import pandas as pd

V2_ROOT = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data"
OUT_DIR = f"{V2_ROOT}/06_entropy/output"
EGENE_LISTS = {
    "scfm":     f"{V2_ROOT}/04_egenes/output/egenes_scfm.txt",
    "mv_susie": f"{V2_ROOT}/04_egenes/output/egenes_mvsusie.txt",
    "susie":    f"{V2_ROOT}/04_egenes/output/egenes_susie.txt",
    "case":     f"{V2_ROOT}/04_egenes/output/egenes_case.txt",
    "cafeh":    f"{V2_ROOT}/08_method_comparison/output/five_methods/egenes_cafeh.txt",
}
CT_ORDER = ["T4", "T8", "NK", "Plasma", "BMem", "BIN", "MonoC", "MonoNC", "DC"]

in_tag  = sys.argv[1] if len(sys.argv) > 1 else "union5"
out_tag = sys.argv[2] if len(sys.argv) > 2 else "own5"

pg = pd.read_csv(f"{OUT_DIR}/cs_per_gene_by_celltype_4methods_{in_tag}.tsv", sep="\t")
src = pd.read_csv(f"{OUT_DIR}/cs_count_by_celltype_4methods_{in_tag}.tsv", sep="\t")
methods = [m for m in EGENE_LISTS if m in set(pg["method"])]

kept = []
for m in methods:
    with open(EGENE_LISTS[m]) as fh:
        egenes = {l.strip() for l in fh if l.strip()}
    sub = pg[pg["method"] == m]
    inside = sub[sub["gene"].isin(egenes)]
    outside = sub[~sub["gene"].isin(egenes)]
    lost = int(outside["n_effects"].sum())
    print(f"{m:9s} eGenes {len(egenes):5d}  genes in table {sub['gene'].nunique():5d}  "
          f"kept {inside['gene'].nunique():5d}  effects on non-eGenes dropped: {lost}"
          + ("" if lost == 0 else f"  (genes: {outside.loc[outside.n_effects > 0, 'gene'].nunique()})"))
    kept.append(inside)
own = pd.concat(kept, ignore_index=True)

summary = (own.groupby(["method", "cell_type"], as_index=False)
              .agg(n_effects=("n_effects", "sum"),
                   n_genes_tested=("gene", "nunique"),
                   n_genes_with_effect=("n_effects", lambda s: int((s > 0).sum()))))
summary["method"] = pd.Categorical(summary["method"], methods)
summary["cell_type"] = pd.Categorical(summary["cell_type"], CT_ORDER)
summary = summary.sort_values(["method", "cell_type"]).reset_index(drop=True)

os.makedirs(OUT_DIR, exist_ok=True)
own.to_csv(f"{OUT_DIR}/cs_per_gene_by_celltype_4methods_{out_tag}.tsv", sep="\t", index=False)
summary.to_csv(f"{OUT_DIR}/cs_count_by_celltype_4methods_{out_tag}.tsv", sep="\t", index=False)
print(f"\nWrote cs_count_by_celltype_4methods_{out_tag}.tsv / cs_per_gene_by_celltype_4methods_{out_tag}.tsv")

cmp = summary.merge(src, on=["method", "cell_type"], suffixes=("_own", "_" + in_tag))
cmp["d_effects"] = cmp["n_effects_own"] - cmp[f"n_effects_{in_tag}"]
print(f"\nn_effects own-eGenes minus {in_tag}: max |diff| = {cmp['d_effects'].abs().max()}")
print(cmp[["method", "cell_type", f"n_effects_{in_tag}", "n_effects_own",
           f"n_genes_tested_{in_tag}", "n_genes_tested_own"]].to_string(index=False))
