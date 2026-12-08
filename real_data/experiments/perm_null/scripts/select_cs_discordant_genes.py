"""Gene list of the genotype-shuffled permutation null (docs/real_data_perm_null.md).

Of the 4-way consensus eGenes (2,479), keep the
genes whose credible-set count on the real data is not the same for scFM,
mvSuSiE, SuSiE and CASE. Count definitions: cs_counts.py (scFM / mvSuSiE / CASE
read from the Figure 4 per-gene table; SuSiE = per-cell-type sets merged into
signals).

Writes <out_dir>/cs_count_4methods_wide.tsv (all consensus genes) and
<out_dir>/genes_discordant.tsv (the run's gene list, gene in column 1).
Usage: python select_cs_discordant_genes.py [out_dir]
"""
import os
import sys

import pandas as pd

from cs_counts import susie_signal_count

RD = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data"
GENOTYPE_DIR = "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype"
UNIVERSE = f"{RD}/08_method_comparison/output/with_case/04_egenes/common_egenes_4methods_case.tsv"
COUNTS = f"{RD}/08_method_comparison/output/with_case/08_method_comparison/cs_count_per_egene.tsv"
out_dir = sys.argv[1] if len(sys.argv) > 1 else f"{RD}/experiments/perm_null/geno_perm"
METHODS = ["n_scfm", "n_mvsusie", "n_susie_signal", "n_case"]

genes = [g.strip() for g in open(UNIVERSE) if g.strip() and not g.startswith("gene")]
wide = (pd.read_csv(COUNTS, sep="\t").pivot(index="gene", columns="method", values="n_cs")
          .reindex(genes).rename(columns={"scfm": "n_scfm", "mvsusie": "n_mvsusie", "case": "n_case"}))

rows = []
for i, g in enumerate(genes, 1):
    gdir = f"{GENOTYPE_DIR}/{g}"
    s = susie_signal_count(gdir, g) or {"n_signal": None, "n_sets": None, "max_per_ct": None}
    rows.append({"gene": g, "n_susie_signal": s["n_signal"], "n_susie_sets": s["n_sets"],
                 "n_susie_max_per_ct": s["max_per_ct"],
                 "k": len(open(f"{gdir}/{g}.cell_types.txt").read().split()),
                 "M": sum(1 for _ in open(f"{gdir}/{g}.bim"))})
    if i % 250 == 0:
        print(f"  {i}/{len(genes)}", flush=True)

wide = wide.join(pd.DataFrame(rows).set_index("gene")).reset_index()
wide = wide[["gene"] + METHODS + ["n_susie_sets", "n_susie_max_per_ct", "k", "M"]]
wide[METHODS] = wide[METHODS].astype("Int64")
missing = wide[METHODS].isna().any(axis=1)
if missing.any():
    print(f"WARNING: {int(missing.sum())} genes lack a count for some method: {wide.loc[missing, 'gene'].tolist()[:5]}")
wide["discordant"] = (wide[METHODS].nunique(axis=1) > 1).astype(int)

os.makedirs(out_dir, exist_ok=True)
wide.to_csv(f"{out_dir}/cs_count_4methods_wide.tsv", sep="\t", index=False)
disc = wide[(wide["discordant"] == 1) & ~missing].drop(columns="discordant")
disc.to_csv(f"{out_dir}/genes_discordant.tsv", sep="\t", index=False)

print(f"\nconsensus genes: {len(wide):,}; discordant: {len(disc):,}")
print("mean count (max):", {m: f"{wide[m].mean():.2f} ({int(wide[m].max())})" for m in METHODS})
top = wide.loc[wide["discordant"] == 1, METHODS]
pattern = top.eq(top.max(axis=1), axis=0).apply(lambda r: " + ".join(m[2:] for m in METHODS if r[m]), axis=1)
print("\nmethod(s) with the highest count, discordant genes:")
print(pattern.value_counts().to_string())
