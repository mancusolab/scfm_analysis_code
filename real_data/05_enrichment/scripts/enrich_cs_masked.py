"""Why does Figure 5A separate the methods when credible-set membership does not?
(user, 2026-10-06; follow-up to enrich_cs_rank.py)

For each gene of the universe and each method, the Figure 5A per-gene logistic
regression (fit_enrichment of enrich_per_gene.py: response ~ annotation
membership over ALL variants of the locus) is run with three responses:
  pip      the method's per-variant PIP file, as Figure 5A uses it
           (scFM scfm_pip_all/, mvSuSiE rerun_2026_04 pip.all, SuSiE pruned_2.0 pip.all)
  masked_first  the same PIP set to 0 outside the method's FIRST credible set (rank 1 by lead PIP)
  masked_later  PIP set to 0 outside the second-and-later sets (genes with >= 2 sets)
  masked        PIP set to 0 outside all credible sets
  binary        0/1 credible-set membership (all sets), reference only — the user's
                preferred unit for the first-set question is PIP within the set (2026-10-06)
and the per-gene estimates are meta-analysed with the inverse-variance rule and
filters of meta_analyze.py. Credible sets as in enrich_cs_rank.py (all sets).
If `masked` closes the gap seen under `pip`, the Figure 5A contrast is driven by
the PIP mass each method leaves outside its credible sets; `binary` should sit
near the Mantel-Haenszel result of enrich_cs_rank.py.
Also written: per-gene PIP mass inside / outside credible sets per method.

Usage: python enrich_cs_masked.py <universe.txt> <out_dir>
Outputs: <out_dir>/masked_per_gene.tsv, masked_meta.tsv, pip_mass_per_gene.tsv
"""
import math
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from enrich_cs_rank import GENOTYPE_DIR, credible_sets, in_annotation, load_annotations  # noqa: E402
from enrich_per_gene import PIP_PATHS, fit_enrichment  # noqa: E402

METHODS = ["scfm", "mvsusie", "susie"]
RESPONSES = ["pip", "masked_first", "masked_later", "masked", "binary"]


def pip_vector(gene, method, snpids):
    """Per-variant PIP in bim order via SNPID; None if the file is missing."""
    path = PIP_PATHS[method].format(gene=gene)
    if not os.path.exists(path):
        return None
    df = pd.read_csv(path, sep="\t")
    col = "pip_all" if "pip_all" in df.columns else "pip"
    m = dict(zip(df["SNPID"], np.clip(df[col].astype(float), 0.0, 1.0)))
    v = np.array([m.get(s, np.nan) for s in snpids])
    return None if np.isnan(v).all() else np.nan_to_num(v, nan=0.0)


def meta(per_gene):
    valid = per_gene.dropna(subset=["est", "se"])
    valid = valid[(valid["converged"] == 1) & (valid["se"] > 0) & (valid["se"] <= 10000)]
    rows = []
    for (method, resp, anno), sub in valid.groupby(["method", "response", "anno"]):
        w = 1.0 / sub["se"].pow(2)
        omega = float((w * sub["est"]).sum() / w.sum()); se = float(1.0 / math.sqrt(w.sum()))
        rows.append({"method": method, "response": resp, "anno": anno, "n_genes": len(sub),
                     "meta_or": math.exp(omega), "ci_lower": math.exp(omega - 1.96 * se),
                     "ci_upper": math.exp(omega + 1.96 * se)})
    return pd.DataFrame(rows)


def main():
    universe, out_dir = sys.argv[1], sys.argv[2]
    genes = [g.strip() for g in open(universe) if g.strip() and not g.startswith("gene")]
    annos = load_annotations()
    print(f"{len(genes):,} genes, {len(annos)} annotations", flush=True)
    rows, mass = [], []
    for i, gene in enumerate(genes, 1):
        bim = pd.read_csv(f"{GENOTYPE_DIR}/{gene}/{gene}.bim", sep="\t", header=None, usecols=[0, 1, 3],
                          names=["chrom", "snpid", "pos"], dtype={"chrom": str})
        chrom, pos, M = bim["chrom"].iloc[0].replace("chr", ""), bim["pos"].to_numpy(), len(bim)
        ys = {name: in_annotation(chrom, pos, anno) for name, anno in annos.items()}
        sets = credible_sets(gene)
        for method in METHODS:
            pip = pip_vector(gene, method, bim["snpid"].tolist())
            if pip is None or not sets[method]:
                continue
            ranked = sorted(sets[method], key=lambda t: -t[0])          # rank 1 = highest lead PIP
            member = np.zeros(M, dtype=bool); first = np.zeros(M, dtype=bool); later = np.zeros(M, dtype=bool)
            for r, (_, s) in enumerate(ranked, 1):
                member[list(s)] = True
                (first if r == 1 else later)[list(s)] = True
            responses = {"pip": pip, "masked_first": np.where(first, pip, 0.0),
                         "masked": np.where(member, pip, 0.0), "binary": member.astype(float)}
            if later.any():
                responses["masked_later"] = np.where(later, pip, 0.0)
            mass.append({"gene": gene, "method": method, "n_snps": M, "n_cs_snps": int(member.sum()),
                         "pip_total": float(pip.sum()), "pip_in_cs": float(pip[member].sum()),
                         "pip_outside_cs": float(pip[~member].sum()), "n_sets": len(sets[method])})
            for name, y in ys.items():
                n_anno = int(y.sum())
                if n_anno == 0 or n_anno == M:
                    continue
                for resp, vec in responses.items():
                    try:
                        est, se, conv, reg = fit_enrichment(vec, y)
                    except Exception:
                        est, se, conv, reg = np.nan, np.nan, 0, 0
                    rows.append({"gene": gene, "method": method, "response": resp, "anno": name,
                                 "est": est, "se": se, "converged": conv, "reg": reg})
        if i % 100 == 0:
            print(f"  {i}/{len(genes)}", flush=True)
    per_gene = pd.DataFrame(rows)
    os.makedirs(out_dir, exist_ok=True)
    per_gene.to_csv(f"{out_dir}/masked_per_gene.tsv", sep="\t", index=False)
    pd.DataFrame(mass).to_csv(f"{out_dir}/pip_mass_per_gene.tsv", sep="\t", index=False)
    mt = meta(per_gene)
    mt.to_csv(f"{out_dir}/masked_meta.tsv", sep="\t", index=False)
    print("\nPIP mass per gene (mean): ")
    print(pd.DataFrame(mass).groupby("method")[["pip_total", "pip_in_cs", "pip_outside_cs", "n_cs_snps"]].mean().round(3).to_string())
    for anno in ("Coding_UCSC", "TSS_Hoffman", "Enhancer_Andersson"):
        sub = mt[mt["anno"] == anno].pivot(index="response", columns="method", values=["meta_or", "n_genes"])
        print(f"\n{anno}\n{sub.round(2).to_string()}")
    print(f"\nwrote {out_dir}/masked_per_gene.tsv, masked_meta.tsv, pip_mass_per_gene.tsv")


if __name__ == "__main__":
    main()
