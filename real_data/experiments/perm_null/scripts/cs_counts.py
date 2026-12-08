"""Credible-set counts per gene, one definition per method (experiments/perm_null,
docs/real_data_perm_null.md). Shared by select_cs_discordant_genes.py (real data)
and count_perm_sets.py (permuted data).

  scFM, mvSuSiE  distinct SNP-sets (_distinct_snpset_count, as Figure 4D)
  CASE           signals = distinct SNP-sets of <ID>.case.res.cs.pip.tsv
  SuSiE          per-cell-type sets (<ID>.susie.pruned_2.res.cs.celltype<k>.tsv)
                 merged into signals: two sets join when they share a SNP or
                 their lead SNPs (highest per-cell-type PIP) have |r| >= 0.5
                 (group_signals, the rule of simulation Figures 2 / 3).
A count is None when the method's file is absent (not run), 0 when it is empty.
"""
import os
import sys

import numpy as np
import pandas as pd

V2 = "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
sys.path.insert(0, f"{V2}/sim/_case")
sys.path.insert(0, f"{V2}/real_data/08_method_comparison/scripts")
from score_cs_size_per_signal import group_signals              # noqa: E402
from aggregate_cs_count_per_egene import _distinct_snpset_count  # noqa: E402

SUSIE_COLS = ["gene", "CSIndex", "SNPIndex", "alpha", "c_alpha", "pip_all", "pip_cs"]
NOHEAD_COLS = ["gene", "CS", "SNPIndex", "PIP"]


def _read(path, **kw):
    if not os.path.exists(path):
        return None
    if os.path.getsize(path) == 0:
        return pd.DataFrame()
    try:
        return pd.read_csv(path, sep="\t", **kw)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def scfm_count(path):
    df = _read(path)
    return None if df is None else _distinct_snpset_count(df, "CSIndex", "SNPIndex")


def nohead_count(path):
    """mvSuSiE <ID>.mvsusie.<tag>.res.cs.pip.r.tsv and CASE <ID>.case.res.cs.pip.tsv."""
    df = _read(path, header=None, names=NOHEAD_COLS)
    return None if df is None else _distinct_snpset_count(df, "CS", "SNPIndex")


def susie_sets(gdir, ID, cs_dir=None, cs_tag="susie.pruned_2"):
    """Pooled per-cell-type SuSiE sets of one gene: long frame cell_type, CSIndex, SNPIndex, pip.
    gdir holds the inputs (<ID>.cell_types.txt, <ID>.geno.resid.tsv); the set files
    <ID>.<cs_tag>.res.cs.celltype<k>.tsv are read from cs_dir (default gdir)."""
    cts = open(f"{gdir}/{ID}.cell_types.txt").read().split()
    cs_dir = gdir if cs_dir is None else cs_dir
    parts = []
    for k, ct in enumerate(cts):
        df = _read(f"{cs_dir}/{ID}.{cs_tag}.res.cs.celltype{k}.tsv", header=None, names=SUSIE_COLS)
        if df is None:
            return None
        if len(df):
            parts.append(pd.DataFrame({"cell_type": ct, "CSIndex": df["CSIndex"].astype(int),
                                       "SNPIndex": df["SNPIndex"].astype(int), "pip": df["pip_all"]}))
    if not parts:
        return pd.DataFrame(columns=["cell_type", "CSIndex", "SNPIndex", "pip"])
    return pd.concat(parts, ignore_index=True)


def susie_signal_count(gdir, ID, cs_dir=None, cs_tag="susie.pruned_2"):
    """dict(n_signal, n_sets, max_per_ct) for the SuSiE sets of one gene; None if not run."""
    long = susie_sets(gdir, ID, cs_dir, cs_tag)
    if long is None:
        return None
    sets, leads, cts = [], [], []
    for (ct, _), g in long.groupby(["cell_type", "CSIndex"]):
        sets.append(g["SNPIndex"].to_numpy())
        leads.append(int(g.loc[g["pip"].idxmax(), "SNPIndex"]))
        cts.append(ct)
    n = len(sets)
    out = {"n_sets": n, "max_per_ct": max(pd.Series(cts).value_counts(), default=0) if n else 0}
    if n <= 1:
        out["n_signal"] = n
        return out
    # Shared SNPs alone (zero lead correlation): if they already join every set, LD cannot split them.
    if len(group_signals(sets, list(range(n)), np.zeros((2, n)))) == 1:
        out["n_signal"] = 1
        return out
    cols = sorted(set(leads))
    X = pd.read_csv(f"{gdir}/{ID}.geno.resid.tsv", sep="\t", header=None, usecols=cols).to_numpy()
    sd = X.std(axis=0, ddof=1)
    sd[sd == 0] = 1.0
    Xs = (X - X.mean(axis=0)) / sd
    pos = {c: i for i, c in enumerate(cols)}
    out["n_signal"] = len(group_signals(sets, [pos[l] for l in leads], Xs))
    return out
