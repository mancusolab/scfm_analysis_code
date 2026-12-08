"""scFM enrichment stratified by the sharing class of the gene's fine-mapped
effects, on the scFM eGenes (04_egenes/output/egenes_scfm.txt).

Sharing class is a property of a credible set (Stage 06 rule, written per set
by the scFM fit: <gene>.active_cell_types.tsv, column sharing_class =
shared / partial / CTS), while the enrichment regression is per gene (scFM
pip_all over all variants of the locus ~ annotation membership). A gene whose
credible sets fall into more than one class has no single class, so those
genes are EXCLUDED (user decision, 2026-11-11). Every gene that is left has
one class, and its per-gene estimate (enrich_per_gene.py) is used unchanged:
no new regression is run here.

Per (class, annotation): inverse-variance meta-analysis with the filters of
meta_analyze.py (converged, 0 < se <= 10000). The row class = "all" pools the
three classes (mixed genes still excluded); class = ALL_LABEL is every gene
of the per-gene table.

Usage: python meta_by_sharing_class.py
Env:   MASTER   per-gene scFM enrichment table of the scFM eGenes (default:
                output/sharing_class/all_genes_enrichment_scfm_egenes.tsv = scFM
                rows of output/all_genes_enrichment_master.tsv + the per-gene
                files of output/sharing_class/per_gene_extras/, stacked by
                08_method_comparison/scripts/build_supp_enrichment_sharing_class.sh)
       SCFM_DIR scFM output dir
       OUT_DIR  default 05_enrichment/output/sharing_class
       ALL_LABEL name of the row pooling every gene of MASTER (default all_scfm_egenes)
Outputs: <OUT_DIR>/gene_sharing_class.tsv     gene, n_cs, n_classes, sharing_class
         <OUT_DIR>/meta_enrichment_by_sharing_class.tsv
"""
import math
import os

import pandas as pd

RD = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data"
MASTER = os.environ.get(
    "MASTER", f"{RD}/05_enrichment/output/sharing_class/all_genes_enrichment_scfm_egenes.tsv")
SCFM_DIR = os.environ.get("SCFM_DIR", f"{RD}/01_run_methods/output/scfm")
OUT_DIR = os.environ.get("OUT_DIR", f"{RD}/05_enrichment/output/sharing_class")
CLASSES = ["shared", "partial", "CTS"]
ALL_LABEL = os.environ.get("ALL_LABEL", "all_scfm_egenes")


def gene_classes(genes):
    rows = []
    for g in genes:
        path = f"{SCFM_DIR}/{g}.active_cell_types.tsv"
        cls = pd.read_csv(path, sep="\t")["sharing_class"] if os.path.exists(path) else pd.Series(dtype=str)
        u = sorted(set(cls))
        label = "no_cs" if not u else (u[0] if len(u) == 1 else "mixed")
        rows.append({"gene": g, "n_cs": len(cls), "n_classes": len(u), "sharing_class": label})
    return pd.DataFrame(rows)


def meta(sub):
    w = 1.0 / sub["se"].pow(2)
    omega = float((w * sub["est"]).sum() / w.sum())
    se = float(1.0 / math.sqrt(w.sum()))
    return {"n_genes": len(sub), "meta_est": omega, "meta_se": se, "meta_or": math.exp(omega),
            "ci_lower": math.exp(omega - 1.96 * se), "ci_upper": math.exp(omega + 1.96 * se)}


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    df = pd.read_csv(MASTER, sep="\t")
    df = df[df["method"] == "scfm"]
    gc = gene_classes(sorted(df["gene"].unique()))
    gc.to_csv(f"{OUT_DIR}/gene_sharing_class.tsv", sep="\t", index=False)
    print(gc["sharing_class"].value_counts().to_string())

    df = df.merge(gc[["gene", "sharing_class"]], on="gene")
    valid = df.dropna(subset=["est", "se"])
    valid = valid[(valid["converged"] == 1) & (valid["se"] > 0) & (valid["se"] <= 10000)]
    n_class = gc["sharing_class"].value_counts()
    rows = []
    for anno, a in valid.groupby("anno"):
        strata = {c: a[a["sharing_class"] == c] for c in CLASSES}
        strata["all"] = a[a["sharing_class"].isin(CLASSES)]
        strata[ALL_LABEL] = a
        for name, sub in strata.items():
            if len(sub):
                n_in = int(n_class.get(name, 0)) if name in CLASSES else (
                    int(n_class.reindex(CLASSES).sum()) if name == "all" else len(gc))
                rows.append({"sharing_class": name, "anno": anno, "n_genes_class": n_in, **meta(sub)})
    out = pd.DataFrame(rows)
    # Difference between classes: Cochran Q over the three class estimates (2 df).
    het = []
    for anno, a in out[out["sharing_class"].isin(CLASSES)].groupby("anno"):
        w = 1.0 / a["meta_se"].pow(2)
        mu = (w * a["meta_est"]).sum() / w.sum()
        het.append({"anno": anno, "Q_between_classes": float((w * (a["meta_est"] - mu).pow(2)).sum()),
                    "Q_df": len(a) - 1})
    out = out.merge(pd.DataFrame(het), on="anno", how="left")
    out.to_csv(f"{OUT_DIR}/meta_enrichment_by_sharing_class.tsv", sep="\t", index=False, float_format="%.5g")
    print(out.pivot(index="anno", columns="sharing_class", values="meta_or").round(2).to_string())
    print(out.pivot(index="anno", columns="sharing_class", values="n_genes").to_string())


if __name__ == "__main__":
    main()
