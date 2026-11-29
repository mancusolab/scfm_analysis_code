"""Credible-set enrichment by credible-set rank — scFM / mvSuSiE / SuSiE
(advisor, 2026-10-06: "enrichment with only the first CS of scFM and mvSuSiE —
if similar, the difference comes from a larger number of false-positive CSs for
mvSuSiE").

Unit: credible-set VARIANTS, not PIP. Per gene, the variants of a credible set
are hits and the rest of the locus (all variants in <gene>.bim) is background;
per annotation a 2x2 table (in annotation x in credible set). Tables are pooled
across genes with the Mantel-Haenszel odds ratio (Robins-Breslow-Greenland
variance for the 95% interval). This sidesteps two features of the Figure 5A
regression: its sensitivity to background PIP mass (a ~1/M PIP floor collapsed
scFM's odds ratios, 2026-09-30) and the genes it drops when the per-gene
logistic fit fails (scFM loses far more genes than SuSiE).

Credible sets per method (same files as Figure 4):
  scFM     scfm_nopcf_all/s0/<g>.check_null.cs.tsv   (SNPIndex 0-based; pip_all) — sets with
           identical variant membership collapsed (L=10 redundancy, memory project_scfm_l10_redundancy)
  mvSuSiE  <g>.mvsusie.rerun_2026_04.res.cs.pip.r.tsv (SNP_index 1-BASED; pip)
  SuSiE    <g>.susie.pruned_2.res.cs.celltype<k>.tsv  (SNPIndex 0-based; pip_all), one set per
           (cell type, CSIndex); pooled per gene
Rank within gene = descending lead PIP (largest PIP among the set's variants),
the same rule for every method; scFM's effect 1 is the top-ranked set in almost
all genes. Strata: first (rank 1), later (rank >= 2), all. A variant in several
sets of one stratum counts once.

Annotations: the 17 LDSC baseline BEDs of Figure 5A (CTCF_Hoffman dropped,
different build); variant positions from <g>.bim (chr, pos; the pip files' SNPIDs
are chr_pos_..., the same coordinates).

Usage: python enrich_cs_rank.py <universe.txt> <out_dir>
Outputs: <out_dir>/cs_rank_counts.tsv  gene, method, stratum, anno, a, b, c, d, n_sets
         <out_dir>/cs_rank_OR.tsv      method, stratum, anno, n_genes, n_sets, n_cs_snps,
                                       n_cs_snps_in_anno, frac_in_anno, bg_frac_in_anno, OR, lower, upper
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

V2 = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data"
GENOTYPE_DIR = "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype"
SCFM_CS_DIR = f"{V2}/01_run_methods/output/scfm_nopcf_all/s0"
ANNO_DIR = "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/data/LDSC/baseline_annotation"
DROP_ANNOS = {"CTCF_Hoffman"}
STRATA = {"first": lambda r: r == 1, "later": lambda r: r >= 2, "all": lambda r: r >= 1}


def load_annotations():
    """{name: {chrom: (sorted starts, ends)}} with overlapping intervals merged."""
    out = {}
    for fn in sorted(os.listdir(ANNO_DIR)):
        name = fn[:-4]
        if not fn.endswith(".bed") or name in DROP_ANNOS:
            continue
        df = pd.read_csv(os.path.join(ANNO_DIR, fn), sep="\t", header=None, usecols=[0, 1, 2],
                         names=["chrom", "start", "end"])
        df["chrom"] = df["chrom"].astype(str).str.replace("chr", "", regex=False)
        per = {}
        for chrom, sub in df.groupby("chrom"):
            iv = sub.sort_values("start")[["start", "end"]].to_numpy()
            merged = []
            for s, e in iv:
                if merged and s <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            m = np.array(merged)
            per[chrom] = (m[:, 0], m[:, 1])
        out[name] = per
    return out


def in_annotation(chrom, pos, anno):
    """0/1 per variant: pos within a (merged) interval, inclusive at both ends as in enrich_per_gene.py."""
    y = np.zeros(len(pos), dtype=np.int8)
    if chrom not in anno:
        return y
    starts, ends = anno[chrom]
    i = np.searchsorted(starts, pos, side="right") - 1
    ok = i >= 0
    y[ok] = (pos[ok] <= ends[i[ok]]).astype(np.int8)
    return y


def _read(path, **kw):
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return None
    try:
        return pd.read_csv(path, sep="\t", **kw)
    except pd.errors.EmptyDataError:
        return None


def credible_sets(gene):
    """{method: list of (lead_pip, frozenset(0-based SNP indices))}."""
    out = {"scfm": [], "mvsusie": [], "susie": []}
    df = _read(f"{SCFM_CS_DIR}/{gene}.check_null.cs.tsv")
    if df is not None and len(df):
        seen = set()
        for _, g in df.groupby("CSIndex"):
            s = frozenset(g["SNPIndex"].astype(int))
            if s not in seen:
                seen.add(s)
                out["scfm"].append((float(g["pip_all"].max()), s))
    df = _read(f"{GENOTYPE_DIR}/{gene}/{gene}.mvsusie.rerun_2026_04.res.cs.pip.r.tsv",
               header=None, names=["gene", "CS", "SNP_index", "pip"])
    if df is not None and len(df):
        for _, g in df.groupby("CS"):
            out["mvsusie"].append((float(g["pip"].max()), frozenset(g["SNP_index"].astype(int) - 1)))
    for f in sorted(glob.glob(f"{GENOTYPE_DIR}/{gene}/{gene}.susie.pruned_2.res.cs.celltype*.tsv")):
        df = _read(f, header=None, names=["gene", "CSIndex", "SNPIndex", "alpha", "c_alpha", "pip_all", "pip_cs"])
        if df is not None and len(df):
            for _, g in df.groupby("CSIndex"):
                out["susie"].append((float(g["pip_all"].max()), frozenset(g["SNPIndex"].astype(int))))
    return out


def mantel_haenszel(a, b, c, d):
    """MH pooled OR with the Robins-Breslow-Greenland 95% interval; tables with n = 0 skipped."""
    a, b, c, d = (np.asarray(x, dtype=float) for x in (a, b, c, d))
    n = a + b + c + d
    keep = n > 0
    a, b, c, d, n = a[keep], b[keep], c[keep], d[keep], n[keep]
    R, S = a * d / n, b * c / n
    if S.sum() == 0 or R.sum() == 0:
        return np.nan, np.nan, np.nan
    orr = R.sum() / S.sum()
    P, Q = (a + d) / n, (b + c) / n
    var = ((P * R).sum() / (2 * R.sum() ** 2) + ((P * S).sum() + (Q * R).sum()) / (2 * R.sum() * S.sum())
           + (Q * S).sum() / (2 * S.sum() ** 2))
    se = np.sqrt(var)
    return orr, orr * np.exp(-1.96 * se), orr * np.exp(1.96 * se)


def main():
    universe, out_dir = sys.argv[1], sys.argv[2]
    genes = [g.strip() for g in open(universe) if g.strip() and not g.startswith("gene")]
    annos = load_annotations()
    print(f"{len(genes):,} genes, {len(annos)} annotations", flush=True)
    rows = []
    for i, gene in enumerate(genes, 1):
        bim = pd.read_csv(f"{GENOTYPE_DIR}/{gene}/{gene}.bim", sep="\t", header=None, usecols=[0, 3],
                          names=["chrom", "pos"], dtype={"chrom": str})
        chrom, pos, M = bim["chrom"].iloc[0].replace("chr", ""), bim["pos"].to_numpy(), len(bim)
        ys = {name: in_annotation(chrom, pos, anno) for name, anno in annos.items()}
        sets = credible_sets(gene)
        for method, lst in sets.items():
            lst = sorted(lst, key=lambda t: -t[0])
            ranks = np.arange(1, len(lst) + 1)
            for stratum, rule in STRATA.items():
                members = [s for r, (_, s) in zip(ranks, lst) if rule(r)]
                hit = np.zeros(M, dtype=bool)
                for s in members:
                    hit[list(s)] = True
                for name, y in ys.items():
                    a = int((hit & (y == 1)).sum()); b = int((hit & (y == 0)).sum())
                    c = int((~hit & (y == 1)).sum()); d = int((~hit & (y == 0)).sum())
                    rows.append((gene, method, stratum, name, a, b, c, d, len(members)))
        if i % 250 == 0:
            print(f"  {i}/{len(genes)}", flush=True)
    counts = pd.DataFrame(rows, columns=["gene", "method", "stratum", "anno", "a", "b", "c", "d", "n_sets"])
    os.makedirs(out_dir, exist_ok=True)
    counts.to_csv(f"{out_dir}/cs_rank_counts.tsv", sep="\t", index=False)

    summ = []
    for (method, stratum, anno), g in counts.groupby(["method", "stratum", "anno"]):
        g = g[g["n_sets"] > 0]                      # genes with a set in this stratum
        if len(g) == 0:
            continue
        orr, lo, hi = mantel_haenszel(g["a"], g["b"], g["c"], g["d"])
        cs = (g["a"] + g["b"]).sum(); bg = (g["c"] + g["d"]).sum()
        summ.append({"method": method, "stratum": stratum, "anno": anno, "n_genes": len(g),
                     "n_sets": int(g["n_sets"].sum()), "n_cs_snps": int(cs), "n_cs_snps_in_anno": int(g["a"].sum()),
                     "frac_in_anno": g["a"].sum() / cs if cs else np.nan,
                     "bg_frac_in_anno": g["c"].sum() / bg if bg else np.nan,
                     "OR": orr, "lower": lo, "upper": hi})
    summ = pd.DataFrame(summ)
    summ.to_csv(f"{out_dir}/cs_rank_OR.tsv", sep="\t", index=False)
    print(summ[summ["anno"].isin(["Coding_UCSC", "Enhancer_Andersson", "Promoter_UCSC"])]
          .pivot_table(index=["anno", "stratum"], columns="method", values="OR").round(2).to_string())
    print(f"wrote {out_dir}/cs_rank_counts.tsv and cs_rank_OR.tsv")


if __name__ == "__main__":
    main()
