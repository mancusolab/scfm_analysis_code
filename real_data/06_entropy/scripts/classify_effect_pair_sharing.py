#!/usr/bin/env python
"""Cell-type sharing pattern between the first two scFM effects of each eGene.

For every scFM eGene with >= 2 distinct credible sets, compare the active
cell-type set of effect 1 (A) with that of effect 2 (B), effects ranked by
credible-set index:

  identical            A == B
  nested_2_in_1        B is a proper subset of A
  nested_1_in_2        A is a proper subset of B
  partial_overlap      A and B intersect, neither contains the other
  disjoint             A and B do not intersect

Credible sets with the same SNP set inside a gene are collapsed first (the
L = 10 redundancy; three known genes), keeping the lowest index.

Chance baseline: effect 2 is shuffled across genes and the pair re-classified.
Two matchings are reported:
  tested_set   shuffle among genes tested in exactly the same cell types
               (genes alone in their stratum keep their observed class)
  n_tested     shuffle among genes tested in the same number of cell types

Inputs (scFM fit, 01_run_methods/output/scfm/, one fit per gene):
  <scfm_dir>/<gene>.active_cell_types.tsv   membership per credible set
  <scfm_dir>/<gene>.check_null.cs.tsv       SNPs per credible set
  <scfm_dir>/<gene>.entropy.tsv             cell types tested (column cell_type)

Outputs in <out_dir>:
  effect_pair_sharing_per_gene.tsv
  effect_pair_sharing_summary.tsv
  effect_pair_sharing_by_n_tested.tsv
"""
import argparse
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CLASSES = ["identical", "nested_2_in_1", "nested_1_in_2", "partial_overlap", "disjoint"]


def classify(a, b):
    if a == b:
        return "identical"
    if b < a:
        return "nested_2_in_1"
    if a < b:
        return "nested_1_in_2"
    if a & b:
        return "partial_overlap"
    return "disjoint"


def load_gene(scfm_dir, gene):
    """Return (rows of distinct credible sets, tested cell types) or None."""
    act = pd.read_csv(os.path.join(scfm_dir, f"{gene}.active_cell_types.tsv"), sep="\t")
    if act.empty:
        return None
    cs = pd.read_csv(os.path.join(scfm_dir, f"{gene}.check_null.cs.tsv"), sep="\t")
    snpset = cs.groupby("CSIndex").SNPIndex.apply(frozenset)
    act = act.sort_values("CSIndex")
    act["snpset"] = act.CSIndex.map(snpset)
    act = act.drop_duplicates("snpset", keep="first")
    ent = pd.read_csv(os.path.join(scfm_dir, f"{gene}.entropy.tsv"), sep="\t", usecols=["cell_type"])
    tested = frozenset(ent.cell_type.unique())
    return act, tested


def permute(pairs, stratum_col, n_perm, rng):
    counts = np.zeros((n_perm, len(CLASSES)), dtype=int)
    a = pairs.A.values
    groups = [idx for idx in pairs.groupby(stratum_col).indices.values()]
    for r in range(n_perm):
        b = pairs.B.values.copy()
        for idx in groups:
            b[idx] = b[rng.permutation(idx)]
        cls = pd.Series([classify(x, y) for x, y in zip(a, b)]).value_counts()
        counts[r] = [cls.get(c, 0) for c in CLASSES]
    return counts


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--scfm-dir", default=os.path.join(ROOT, "01_run_methods/output/scfm"))
    p.add_argument("--egenes", default=os.path.join(ROOT, "04_egenes/output/egenes_scfm.txt"))
    p.add_argument("--out-dir", default=os.path.join(ROOT, "06_entropy/output/effect_pair_sharing"))
    p.add_argument("--n-perm", type=int, default=10000)
    p.add_argument("--seed", type=int, default=1)
    args = p.parse_args()
    if "_archive" in os.path.abspath(args.scfm_dir):
        raise SystemExit(f"result folder not allowed: {args.scfm_dir}")

    genes = [g.split()[0] for g in open(args.egenes) if g.strip()]
    rows, n_single, n_collapsed = [], 0, 0
    for gene in genes:
        loaded = load_gene(args.scfm_dir, gene)
        if loaded is None:
            continue
        act, tested = loaded
        m_cols = [c for c in act.columns if c.startswith("m_")]
        if len(act) < 2:
            n_single += 1
            n_collapsed += int(pd.read_csv(
                os.path.join(args.scfm_dir, f"{gene}.active_cell_types.tsv"), sep="\t").shape[0] > 1)
            continue
        e1, e2 = act.iloc[0], act.iloc[1]
        a = frozenset(c[2:] for c in m_cols if e1[c] == 1)
        b = frozenset(c[2:] for c in m_cols if e2[c] == 1)
        rows.append(dict(
            gene=gene, n_credible_sets=len(act), n_tested=len(tested),
            tested_cell_types=",".join(sorted(tested)),
            effect1_index=e1.CSIndex, effect2_index=e2.CSIndex,
            effect1_lead_snp=e1.top_pip_snp, effect2_lead_snp=e2.top_pip_snp,
            effect1_active=",".join(sorted(a)), effect2_active=",".join(sorted(b)),
            n_shared=len(a & b), n_only_effect1=len(a - b), n_only_effect2=len(b - a),
            jaccard=len(a & b) / len(a | b), sharing_pattern=classify(a, b), A=a, B=b))
    pairs = pd.DataFrame(rows)
    print(f"eGenes read: {len(genes)}; single effect: {n_single} "
          f"(of which collapsed from duplicated credible sets: {n_collapsed}); "
          f"two or more effects: {len(pairs)}")

    os.makedirs(args.out_dir, exist_ok=True)
    pairs.drop(columns=["A", "B"]).to_csv(
        os.path.join(args.out_dir, "effect_pair_sharing_per_gene.tsv"), sep="\t", index=False)

    obs = pairs.sharing_pattern.value_counts().reindex(CLASSES, fill_value=0)
    summary = pd.DataFrame({"sharing_pattern": CLASSES, "n_genes": obs.values,
                            "proportion": obs.values / len(pairs)})
    rng = np.random.default_rng(args.seed)
    for label, col in [("tested_set", "tested_cell_types"), ("n_tested", "n_tested")]:
        sim = permute(pairs, col, args.n_perm, rng)
        exp = sim.mean(axis=0)
        summary[f"expected_{label}"] = exp
        summary[f"ratio_{label}"] = obs.values / exp
        summary[f"lo95_{label}"] = np.percentile(sim, 2.5, axis=0)
        summary[f"hi95_{label}"] = np.percentile(sim, 97.5, axis=0)
        summary[f"p_{label}"] = (1 + (np.abs(sim - exp) >= np.abs(obs.values - exp)).sum(axis=0)) / (args.n_perm + 1)
    sizes = pairs.groupby("tested_cell_types").size()
    print(f"tested-set strata: {len(sizes)}; genes alone in their stratum: {(sizes == 1).sum()}")
    summary.to_csv(os.path.join(args.out_dir, "effect_pair_sharing_summary.tsv"),
                   sep="\t", index=False, float_format="%.4g")
    by_k = (pairs.groupby(["n_tested", "sharing_pattern"]).size().unstack(fill_value=0)
            .reindex(columns=CLASSES, fill_value=0).reset_index())
    by_k.to_csv(os.path.join(args.out_dir, "effect_pair_sharing_by_n_tested.tsv"), sep="\t", index=False)
    print(summary.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
    print(by_k.to_string(index=False))


if __name__ == "__main__":
    main()
