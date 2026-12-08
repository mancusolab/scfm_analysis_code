#!/usr/bin/env python
"""
Stage 12c -- pairwise sign concordance of scFM effects between cell types.

For every scFM effect (credible set) and every pair of cell types, the effect
is CONCORDANT when the two per-cell-type effects have the same sign and
DISCORDANT when the signs differ. The per-cell-type effect is `bbar`, the
PIP-weighted posterior mean over the credible set (per-gene covar sidecar,
Stage 12 doc section "per-gene output").

Effect set per pair, two definitions written side by side:
  both   : both cell types are active for the effect (m_<ct> == 1 in
           effect_celltype_membership.tsv). Primary; a discordant effect here
           is an effect present in both cell types with opposite directions.
  either : at least one of the two is active. The inactive cell type's sign is
           mostly noise, so this drifts toward 0.5 as sharing weakens; it is a
           sensitivity, not a sign-flip estimate.

Unit: one effect (gene x effect index); no per-gene averaging. Effects whose
bbar sits at the numerical floor (|bbar| < 1e-10 in either cell type; the
three degenerate genes of the Stage 12 doc) have no sign and are dropped.

Input : output/per_gene/*.covar.tsv
        ../06_entropy/output/effect_celltype_membership.tsv
Output: output/sign_concordance/ct_sign_concordance.tsv
            ct_i ct_j n_both n_conc_both frac_both n_either n_conc_either frac_either
        output/sign_concordance/discordant_effects_both_active.tsv
            one row per discordant effect x pair (both active)

Usage: python aggregate_ct_sign_concordance.py
"""
import glob
import os

import pandas as pd

ROOT = "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
STAGE = f"{ROOT}/real_data/12_ct_sharing"
IN_DIR = f"{STAGE}/output/per_gene"
OUT_DIR = f"{STAGE}/output/sign_concordance"
MEMB_TSV = f"{ROOT}/real_data/06_entropy/output/effect_celltype_membership.tsv"
CT_ORDER = ["T4", "T8", "NK", "Plasma", "BMem", "BIN", "MonoC", "MonoNC", "DC"]
FLOOR = 1e-10

os.makedirs(OUT_DIR, exist_ok=True)

cols = ["gene", "effect", "ct_i", "ct_j", "bbar_i", "bbar_j", "top_pip_snp", "top_pip"]
files = sorted(glob.glob(f"{IN_DIR}/*.covar.tsv"))
cov = pd.concat((pd.read_csv(f, sep="\t", usecols=cols) for f in files), ignore_index=True)
cov = cov[cov.ct_i != cov.ct_j]

memb = pd.read_csv(MEMB_TSV, sep="\t")
act = memb.melt(id_vars=["gene", "effect"], value_vars=[f"m_{c}" for c in CT_ORDER],
                var_name="ct", value_name="active")
act["ct"] = act.ct.str[2:]

cov = cov.merge(memb[["gene", "effect", "sharing_class"]], on=["gene", "effect"])
for s in ("i", "j"):
    cov = cov.merge(act.rename(columns={"ct": f"ct_{s}", "active": f"active_{s}"}),
                    on=["gene", "effect", f"ct_{s}"])
n0 = len(cov)
cov = cov[(cov.bbar_i.abs() >= FLOOR) & (cov.bbar_j.abs() >= FLOOR)].copy()
print(f"effect x pair rows: {n0:,}; dropped at the numerical floor: {n0 - len(cov):,}")

# One orientation per pair: ct_i earlier than ct_j in CT_ORDER.
rank = {c: k for k, c in enumerate(CT_ORDER)}
swap = cov.ct_i.map(rank) > cov.ct_j.map(rank)
for a, b in (("ct_i", "ct_j"), ("bbar_i", "bbar_j"), ("active_i", "active_j")):
    cov.loc[swap, [a, b]] = cov.loc[swap, [b, a]].values
assert not cov.duplicated(["gene", "effect", "ct_i", "ct_j"]).any()

cov["concordant"] = (cov.bbar_i * cov.bbar_j) > 0
cov["both"] = (cov.active_i == 1) & (cov.active_j == 1)
cov["either"] = (cov.active_i == 1) | (cov.active_j == 1)

def summarise(d, tag):
    g = d.groupby(["ct_i", "ct_j"]).concordant.agg(["size", "sum"])
    g.columns = [f"n_{tag}", f"n_conc_{tag}"]
    g[f"frac_{tag}"] = g[f"n_conc_{tag}"] / g[f"n_{tag}"]
    return g

out = summarise(cov[cov.both], "both").join(summarise(cov[cov.either], "either"), how="outer")
out = out.reset_index()
out["o"] = out.ct_i.map(rank) * 10 + out.ct_j.map(rank)
out = out.sort_values("o").drop(columns="o")
out.to_csv(f"{OUT_DIR}/ct_sign_concordance.tsv", sep="\t", index=False, float_format="%.4f")

disc = cov[cov.both & ~cov.concordant][
    ["gene", "effect", "ct_i", "ct_j", "bbar_i", "bbar_j", "top_pip_snp", "top_pip", "sharing_class"]]
disc.to_csv(f"{OUT_DIR}/discordant_effects_both_active.tsv", sep="\t", index=False)

b = cov[cov.both]
print(f"both active : {len(b):,} effect x pair rows, {b.concordant.mean():.3f} concordant, "
      f"pair range {out.frac_both.min():.3f}-{out.frac_both.max():.3f}, "
      f"n per pair {int(out.n_both.min())}-{int(out.n_both.max())}")
print(f"discordant (both active): {len(disc):,} rows, "
      f"{disc[['gene', 'effect']].drop_duplicates().shape[0]:,} effects, {disc.gene.nunique():,} genes")
print(out.to_string(index=False))
