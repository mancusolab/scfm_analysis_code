#!/usr/bin/env python3
"""Credible set replication in FinnGen, per OneK1K cell type (SuSiE, mvSuSiE or scFM).

Unit: one credible set in one OneK1K cell type that was tested for the gene
and has a FinnGen level 1 counterpart (Plasma has none). Credible sets with
the same SNP set in a gene are counted once.

A set is replicated in a cell type when its lead SNP has FinnGen p < 0.05 in
the mapped FinnGen cell type and the FinnGen effect has the same direction as
the OneK1K marginal effect in that cell type. Denominator: sets whose gene
FinnGen tested in that cell type and whose lead SNP is in the FinnGen file.
Each cell type is scored twice: sets the method calls active there, and sets
it calls inactive there. Active: scFM loading p_i >= 1/(2k)
(<gene>.active_cell_types.tsv); mvSuSiE per-set lfsr <= 0.01
(<gene>.mvsusie.res.cs_lfsr.tsv). SuSiE is fitted per cell type, so a
SuSiE credible set is scored only in the cell type it was found in (active);
it has no inactive group.

Outputs (in --out-dir, <m> = susie, mvsusie or scfm):
  <m>_lead_marginal.tsv            OneK1K marginal effect of every lead SNP
  <m>_cs_celltype_replication.tsv  one row per credible set and cell type
  <m>_replication_by_celltype.tsv  counts and rates per cell type and group
  <m>_replication_table.tsv        one row per cell type, active next to inactive
"""
import argparse
import csv
import gzip
import os
from collections import defaultdict
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy import stats

CT_MAP = {"T4": "CD4_T", "T8": "CD8_T", "NK": "NK", "BIN": "B", "BMem": "B",
          "MonoC": "Mono", "MonoNC": "Mono", "DC": "DC"}
CT_NAME = {"T4": "CD4 T cell", "T8": "CD8 T cell", "NK": "Natural killer cell",
           "BIN": "Naive B cell", "BMem": "Memory B cell", "MonoC": "Classical monocyte",
           "MonoNC": "Non-classical monocyte", "DC": "Dendritic cell"}
ALPHA = 0.05
LFSR = 0.01
A = None


def marginal(job):
    """Simple regression of each cell type's expression on each lead SNP."""
    gene, idxs = job
    gd = os.path.join(A.geno_dir, gene)
    cts = open(os.path.join(gd, f"{gene}.cell_types.txt")).read().split()
    X = pd.read_csv(os.path.join(gd, f"{gene}.geno.resid.tsv"), sep="\t", header=None,
                    usecols=sorted(idxs)).to_numpy(float)
    Y = pd.read_csv(os.path.join(gd, f"{gene}.pheno.resid.m.tsv"), sep="\t", header=None).to_numpy(float)
    assert Y.shape[1] == len(cts), gene
    n = X.shape[0]
    X = X - X.mean(0)
    Y = Y - Y.mean(0)
    out = []
    for j, idx in enumerate(sorted(idxs)):
        x = X[:, j]
        sxx = x @ x
        for c, ct in enumerate(cts):
            b = (x @ Y[:, c]) / sxx
            r = Y[:, c] - b * x
            se = np.sqrt((r @ r) / (n - 2) / sxx)
            p = 2 * stats.t.sf(abs(b / se), n - 2)
            out.append((gene, idx, ct, n, b, se, p))
    return out


def wilson(k, n, z=1.959964):
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def main():
    global A
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", required=True, choices=["SuSiE", "mvSuSiE", "scFM"])
    ap.add_argument("--harmonised-dir", required=True)
    ap.add_argument("--geno-dir", required=True)
    ap.add_argument("--scfm-dir", required=True)
    ap.add_argument("--mvsusie-dir", required=True)
    ap.add_argument("--finngen-cis-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--threads", type=int, default=8)
    A = ap.parse_args()
    os.makedirs(A.out_dir, exist_ok=True)
    tag = A.method.lower()

    # credible sets of the method; drop sets that repeat a SNP set within a gene
    members = defaultdict(set)
    lead = {}
    for r in csv.DictReader(open(os.path.join(A.harmonised_dir, "cs_snps.tsv")), delimiter="\t"):
        if r["method"] != A.method:
            continue
        # SuSiE sets are per cell type: the cell type is part of the set id
        cs_id = r["cs_id"] if A.method != "SuSiE" else f'{r["cell_type"]}:{r["cs_id"]}'
        k = (r["gene"], cs_id)
        members[k].add(r["snp_id"])
        if r["is_lead"] == "1":
            lead[k] = (int(r["snp_index"]), r["snp_id"])
    seen, sets = set(), []
    for k in sorted(members, key=lambda k: (k[0], len(k[1]), k[1])):
        own = k[1].split(":")[0] if A.method == "SuSiE" else ""
        sig = (k[0], own, frozenset(members[k]))
        if sig not in seen:
            seen.add(sig)
            sets.append(k)
    print(f"{A.method} credible sets: {len(members)}, distinct SNP sets: {len(sets)}", flush=True)

    # OneK1K marginal effects at the lead SNPs
    jobs = defaultdict(set)
    for k in sets:
        jobs[k[0]].add(lead[k][0])
    with Pool(A.threads) as pool:
        res = pool.map(marginal, list(jobs.items()), chunksize=20)
    marg = {}
    with open(os.path.join(A.out_dir, f"{tag}_lead_marginal.tsv"), "w") as fh:
        fh.write("gene\tsnp_index\tcell_type\tn\tbeta\tse\tpval\n")
        for rows in res:
            for g, idx, ct, n, b, se, p in rows:
                fh.write(f"{g}\t{idx}\t{ct}\t{n}\t{b:.6g}\t{se:.6g}\t{p:.6g}\n")
                marg[(g, idx, ct)] = (b, p)

    # FinnGen statistics at the lead SNPs, and the genes FinnGen tested
    want = {(k[0], lead[k][1]) for k in sets}
    fg = {}
    for r in csv.DictReader(open(os.path.join(A.harmonised_dir, "finngen_matched.tsv")), delimiter="\t"):
        if (r["gene"], r["snp_id"]) in want:
            fg[(r["gene"], r["snp_id"], r["finngen_cell_type"])] = (float(r["beta_counted"]), float(r["pval"]))
    tested = {}
    for f in set(CT_MAP.values()):
        with gzip.open(os.path.join(A.finngen_cis_dir,
                                    f"finngen_multiome_v1.eQTL.l1.{f}.cis_acat.tsv.gz"), "rt") as fh:
            next(fh)
            tested[f] = {l.split("\t", 1)[0] for l in fh}

    counts = defaultdict(lambda: defaultdict(int))
    with open(os.path.join(A.out_dir, f"{tag}_cs_celltype_replication.tsv"), "w") as fh:
        fh.write("gene\tcs_id\tlead_snp\tcell_type\tfinngen_cell_type\tactive\tonek1k_beta\tonek1k_pval\t"
                 "gene_tested\tlead_matched\tfinngen_beta\tfinngen_pval\tsame_direction\treplicated\n")
        for g, cs in sets:
            idx, snp = lead[(g, cs)]
            cts = open(os.path.join(A.geno_dir, g, f"{g}.cell_types.txt")).read().split()
            if A.method == "SuSiE":
                act = {cs.split(":")[0]: 1}
            elif A.method == "scFM":
                row = next(r for r in csv.DictReader(
                    open(os.path.join(A.scfm_dir, f"{g}.active_cell_types.tsv")), delimiter="\t")
                    if r["CSIndex"] == cs)
                act = {ct: int(row[f"m_{ct}"]) for ct in cts}
            else:
                row = next(r for r in csv.DictReader(
                    open(os.path.join(A.mvsusie_dir, f"{g}.mvsusie.res.cs_lfsr.tsv")),
                    delimiter="\t") if r["CS"] == cs)
                act = {ct: int(float(row[ct]) <= LFSR) for ct in cts}
            for ct in cts:
                if ct not in CT_MAP or ct not in act:
                    continue
                f = CT_MAP[ct]
                active = act[ct]
                b1, p1 = marg[(g, idx, ct)]
                gt = int(g in tested[f])
                hit = fg.get((g, snp, f))
                c = counts[(ct, "active" if active else "inactive")]
                c["n_sets"] += 1
                c["n_gene_tested"] += gt
                if hit is None:
                    fh.write(f"{g}\t{cs}\t{snp}\t{ct}\t{f}\t{active}\t{b1:.6g}\t{p1:.6g}\t{gt}\t0\tNA\tNA\tNA\tNA\n")
                    continue
                b2, p2 = hit
                same = int(b1 * b2 > 0)
                rep = int(same and p2 < ALPHA)
                c["n_scored"] += 1
                c["n_nominal"] += int(p2 < ALPHA)
                c["n_same_direction"] += same
                c["n_replicated"] += rep
                fh.write(f"{g}\t{cs}\t{snp}\t{ct}\t{f}\t{active}\t{b1:.6g}\t{p1:.6g}\t{gt}\t1\t"
                         f"{b2:.6g}\t{p2:.6g}\t{same}\t{rep}\n")

    cols = ["n_sets", "n_gene_tested", "n_scored", "n_nominal", "n_same_direction", "n_replicated"]
    by_ct = os.path.join(A.out_dir, f"{tag}_replication_by_celltype.tsv")
    with open(by_ct, "w") as fh:
        fh.write("cell_type\tfinngen_cell_type\tgroup\t" + "\t".join(cols) +
                 "\treplication_rate\tci_low\tci_high\n")
        for ct in CT_MAP:
            for grp in ("active", "inactive"):
                c = counts[(ct, grp)]
                n, k = c["n_scored"], c["n_replicated"]
                lo, hi = wilson(k, n)
                rate = k / n if n else float("nan")
                fh.write(f"{ct}\t{CT_MAP[ct]}\t{grp}\t" + "\t".join(str(c[x]) for x in cols) +
                         f"\t{rate:.4f}\t{lo:.4f}\t{hi:.4f}\n")
    with open(os.path.join(A.out_dir, f"{tag}_replication_table.tsv"), "w") as fh:
        fh.write("cell_type\tcell_type_name\tfinngen_cell_type\tactive_sets_scored\tactive_replicated\t"
                 "active_rate\tinactive_sets_scored\tinactive_replicated\tinactive_rate\n")
        for ct in CT_MAP:
            a, i = counts[(ct, "active")], counts[(ct, "inactive")]
            ra = a["n_replicated"] / a["n_scored"] if a["n_scored"] else float("nan")
            ri = i["n_replicated"] / i["n_scored"] if i["n_scored"] else float("nan")
            fh.write(f"{ct}\t{CT_NAME[ct]}\t{CT_MAP[ct]}\t{a['n_scored']}\t{a['n_replicated']}\t{ra:.4f}\t"
                     f"{i['n_scored']}\t{i['n_replicated']}\t{ri:.4f}\n")
    print(open(by_ct).read())


if __name__ == "__main__":
    main()
