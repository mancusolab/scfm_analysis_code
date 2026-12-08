"""Per-unit cell-type membership for SuSiE and mvSuSiE (supplementary upset).

Usage:
    build_membership_susie_mvsusie.py <susie|mvsusie> <egene_list> <out_tsv>

Output: one row per unit, columns  gene, unit, m_<CT> x 9, n_active_CT, k,
sharing_class (same m_<CT> layout as effect_celltype_membership.tsv, the
Figure 6B input). k = number of cell types the gene was fit in;
sharing_class is the Figure 6A rule on n_active_CT: 0 = none, 1 = CTS,
k = shared, otherwise partial.

Definitions:
  mvsusie  unit = one credible set of mvsusie/<ID>.mvsusie.res.cs_lfsr.tsv;
           a cell type is active if that set's lfsr <= 0.01. Sets with no
           active cell type stay in the table (the plot drops them).
  susie    unit = one signal. SuSiE is fit once per cell type
           (susie/<ID>.susie.res.cs.celltype<j>.tsv); per-cell-type
           credible sets that share at least one SNP are merged (transitive).
           A cell type is active if its own fit contributed a set.
           NOTE: shared SNP only, no lead-SNP LD rule. This differs from the
           simulation Figures 2 / 3 signal rule (shared SNP or |r| >= 0.5).
"""
import os
import sys

import pandas as pd

V2 = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data"
INPUT_ROOT = os.environ.get("SCFM_INPUT_ROOT", f"{V2}/00_preprocessing/output/inputs_corrected")
SUSIE_DIR = os.environ.get("SUSIE_DIR", f"{V2}/01_run_methods/output/susie")
MVSUSIE_DIR = os.environ.get("MVSUSIE_DIR", f"{V2}/01_run_methods/output/mvsusie")
for _p in (SUSIE_DIR, MVSUSIE_DIR):
    if "_archive" in _p or "scfm_analysis/real_data/genotype" in _p:
        sys.exit(f"result folder not allowed: {_p}")

# Fixed CT order: must match compute_membership.py
CT_ORDER = ["T4", "T8", "NK", "Plasma", "BMem", "BIN", "MonoC", "MonoNC", "DC"]
LFSR_THRESHOLD = 0.01


def cell_types(gene):
    with open(f"{INPUT_ROOT}/{gene}/{gene}.cell_types.txt") as f:
        return f.read().split()


def sharing_class(n_active, k):
    if n_active == 0:
        return "none"
    if n_active == 1:
        return "CTS"
    return "shared" if n_active == k else "partial"


def mvsusie_units(gene):
    path = f"{MVSUSIE_DIR}/{gene}.mvsusie.res.cs_lfsr.tsv"
    if not os.path.exists(path):
        return None
    df = pd.read_csv(path, sep="\t")
    out = []
    for _, row in df.iterrows():
        active = {ct for ct in df.columns[2:] if row[ct] <= LFSR_THRESHOLD}
        out.append((row["CS"], active))
    return out


def susie_units(gene):
    sets = []  # (cell type, set of SNP indices)
    for j, ct in enumerate(cell_types(gene)):
        path = f"{SUSIE_DIR}/{gene}.susie.res.cs.celltype{j}.tsv"
        if not os.path.exists(path) or os.path.getsize(path) == 0:
            continue
        df = pd.read_csv(path, sep="\t", header=None, usecols=[1, 2],
                         names=["cs", "snp"])
        for _, g in df.groupby("cs"):
            sets.append((ct, set(g["snp"])))
    if not sets:
        return None
    # union-find over sets that share a SNP
    parent = list(range(len(sets)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for a in range(len(sets)):
        for b in range(a + 1, len(sets)):
            if sets[a][1] & sets[b][1]:
                parent[find(a)] = find(b)
    signals = {}
    for i, (ct, _) in enumerate(sets):
        signals.setdefault(find(i), set()).add(ct)
    units = [(f"S{n + 1}", cts) for n, cts in enumerate(signals.values())]
    return units, len(sets)


def main(method, egene_list, out_tsv):
    genes = [g.strip() for g in open(egene_list) if g.strip()]
    rows, missing, n_sets = [], [], 0
    for gene in genes:
        if method == "mvsusie":
            units = mvsusie_units(gene)
        else:
            res = susie_units(gene)
            units = None
            if res is not None:
                units, n = res
                n_sets += n
        if units is None:
            missing.append(gene)
            continue
        for unit, active in units:
            unknown = active - set(CT_ORDER)
            if unknown:
                sys.exit(f"{gene}: unknown cell type(s) {unknown}")
            m = [int(ct in active) for ct in CT_ORDER]
            k = len(cell_types(gene))
            rows.append([gene, unit] + m + [sum(m), k, sharing_class(sum(m), k)])
    cols = (["gene", "unit"] + [f"m_{ct}" for ct in CT_ORDER]
            + ["n_active_CT", "k", "sharing_class"])
    out = pd.DataFrame(rows, columns=cols)
    out.to_csv(out_tsv, sep="\t", index=False)

    print(f"[{method}] genes in list: {len(genes)}; with units: "
          f"{out['gene'].nunique()}; without: {len(missing)} {missing[:10]}")
    if method == "susie":
        print(f"[{method}] per-cell-type credible sets before merging: {n_sets}")
    print(f"[{method}] units: {len(out)}; with no active cell type: "
          f"{(out['n_active_CT'] == 0).sum()}")
    print(f"[{method}] units by number of active cell types:")
    print(out["n_active_CT"].value_counts().sort_index().to_string())
    print(f"[{method}] units by sharing class:")
    print(out["sharing_class"].value_counts().to_string())
    print(f"[{method}] units per cell type:")
    print(out[[f"m_{ct}" for ct in CT_ORDER]].sum().to_string())
    print(f"Wrote {out_tsv}")


if __name__ == "__main__":
    if len(sys.argv) != 4 or sys.argv[1] not in ("susie", "mvsusie"):
        sys.exit(__doc__)
    main(*sys.argv[1:])
