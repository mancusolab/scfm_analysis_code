#!/usr/bin/env python
"""
Stage 12b -- stratified cross-cell-type effect-sharing correlation.

Follow-up to aggregate_ct_sharing.py (Figure 6D). Same per-effect input (the
per-gene covar sidecar, one row per effect x ordered CT pair), same universe
(effect_celltype_membership.tsv), same uncentered second-moment correlation.
What changes is the effect set and its partition:

  1. optionally keep only effects whose lead PIP (top_pip, the max-alpha SNP
     of the credible set) is > PIP_MIN (--pip-min; default 0 = no filter, all
     CS-pass effects). The 0.5 variant is a sensitivity run: it selects strong,
     broadly visible effects, which are enriched near promoters, so it biases a
     proximal-vs-distal comparison (user note 2026-09-09);
  2. split by |distance| of the lead SNP to the gene's TSS into
        close  : [0, CLOSE_MAX)
        medium : [CLOSE_MAX, MEDIUM_MAX]
        far    : (MEDIUM_MAX, inf)
     Default 5 kb / 100 kb (advisor feedback 2026-09-16): the bins jaxQTL uses
     for its distance-to-TSS figure (Fig 4B, supp Table S11), so the two papers
     read on one axis. It puts 64% of effects in the middle bin. The 10 kb /
     50 kb split (near-equal thirds, 1,198 / 1,426 / 1,087; the default until
     2026-09-16, user decision 2026-09-09) is kept as a sensitivity variant
     (--close-max 10000 --medium-max 50000).
  3. build one k x k effect-sharing correlation per stratum.

Why the distance is computed here and not joined from Stage 06:
  real_data/06_tss_distance/output/all_cs_pip_with_tss_distance.tsv covers
  only the 2,552-gene consensus run, and the *_permethod.tsv variant comes from
  the Stage 01 fit (different L / prior-covariance filter), whose CS index
  space is not guaranteed to match the Stage 06/12 `effect` index. The
  membership TSV already carries top_pip_snp for every effect, the SNP ID
  encodes chr_pos_ref_alt_b37, and TSS/strand come from the same gene-info file
  Stage 06 used, with the same formula (tss = start if '+' else end;
  d = sign * (pos - tss)). Where the lead SNP coincides this reproduces the
  Stage 06 distance exactly, with full coverage of the 12/06 universe.

Lead-SNP ties: within one effect sum_j alpha_lj = 1, so two SNPs cannot both
exceed 0.5; with --pip-min 0.5 the max-PIP SNP is unique by construction.
Without the filter the 36% perfect-LD tie caveat of Stage 12 doc section 6
applies to the lead-SNP *identity*. The full CS tables are not persisted, so
the only tie evidence is the two independent draws on disk: the membership
TSV (canonical) and the covar sidecar, each written by its own idxmax over
bit-identical alphas. Tied SNPs are in perfect LD and therefore close
together, so a tie matters only when the two draws fall in DIFFERENT strata.
Such effects have an undefined stratum and are DROPPED (user decision
2026-09-09, option 3). Two draws agree by chance about half the time for a
two-way tie, so roughly as many boundary-straddling ties again go undetected;
this is stated in the summary TSV and the doc.

Averaging: mean v_ij within (gene, stratum), then across genes within the
stratum -- one point per gene per panel, exactly the 6D convention. A gene
whose effects fall in different strata contributes one point to each.

Pairs supported by fewer than MIN_N genes are masked (NaN) so that a thin
stratum (far) does not show correlations estimated from a handful of genes.
The diagonal is never masked (n_ii >= n_ij).

--check mode: rerun the copied helpers + the 6D averaging with NO PIP filter
and NO strata over the same universe join and compare to
output/ct_sharing_matrix.tsv. Proves the copied code reproduces Stage 12.

Usage:
  python aggregate_ct_sharing_stratified.py [--check] [--min-n N] [--pip-min P]
        [--close-max BP] [--medium-max BP] [--out DIR]
    default --out is output/stratified (pip-min 0, 5 kb / 100 kb). Sensitivity
    runs: --pip-min 0.5 --out output/stratified_pip0.5 ;
          --close-max 10000 --medium-max 50000 --out output/stratified_10k50k
  Also writes strata_def.tsv (stratum, lo, hi, label) that the R plotter reads
  for its strip labels, so the two scripts cannot disagree on the cutoffs.
"""

import glob
import os
import re
import sys

import numpy as np
import pandas as pd

ROOT = "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
STAGE = f"{ROOT}/real_data/12_ct_sharing"
IN_DIR = f"{STAGE}/output/per_gene"
OUT_DIR = f"{STAGE}/output/stratified"
MEMB_TSV = f"{ROOT}/real_data/06_entropy/output/effect_celltype_membership.tsv"
REF_MATRIX = f"{STAGE}/output/ct_sharing_matrix.tsv"
GENE_INFO = ("/project2/nmancuso_8/users/crui/scfm_analysis/real_data/data/"
             "gene_info_grch37_genecode_with_strand.tsv")

PIP_MIN = 0.0           # 0 = no filter (every CS-pass effect has top_pip > 0)
CLOSE_MAX = 5_000       # close  = [0, CLOSE_MAX)
MEDIUM_MAX = 100_000    # medium = [CLOSE_MAX, MEDIUM_MAX]; far = (MEDIUM_MAX, inf)
MIN_N = 30
STRATA = ["close", "medium", "far"]

CHECK = "--check" in sys.argv
def _arg(flag, cast, default):
    return cast(sys.argv[sys.argv.index(flag) + 1]) if flag in sys.argv else default
MIN_N = _arg("--min-n", int, MIN_N)
PIP_MIN = _arg("--pip-min", float, PIP_MIN)
CLOSE_MAX = _arg("--close-max", int, CLOSE_MAX)
MEDIUM_MAX = _arg("--medium-max", int, MEDIUM_MAX)
OUT_DIR = _arg("--out", str, OUT_DIR)
# --primary-only: keep effect == 1 only (scFM's largest-norm effect per gene, the
# set Figure 6D uses). Added 2026-09-12 to test whether the distance-to-TSS
# sharing gradient survives holding signal strength up (dilution vs biology).
PRIMARY_ONLY = "--primary-only" in sys.argv
assert 0 < CLOSE_MAX < MEDIUM_MAX
print(f"PIP_MIN = {PIP_MIN}  PRIMARY_ONLY = {PRIMARY_ONLY}  MIN_N = {MIN_N}  "
      f"cutoffs = {CLOSE_MAX:,} / {MEDIUM_MAX:,} bp  OUT_DIR = {OUT_DIR}")


def kb(bp):
    v = bp / 1000
    return f"{v:g}"

# Canonical display order (lymphoid -> myeloid); copied from
# aggregate_ct_sharing.py:54 (which matches compute_membership.py:31).
CT_ORDER = ["T4", "T8", "NK", "Plasma", "BMem", "BIN", "MonoC", "MonoNC", "DC"]

SNPID_RE = re.compile(r"^chr([0-9XYM]+)_(\d+)_[ACGT]+_[ACGT]+_b37$")


# ----------------------------------------------------------------- helpers
# to_matrix / normalize / emit / show are copied verbatim from
# aggregate_ct_sharing.py:68-110 (the promoted-figure script has no __main__
# guard and cannot be imported without running it). --check mode guards the
# copy against drift.
def to_matrix(long_df, value_col, cts):
    """Symmetric k x k matrix from a long i<=j table. Missing pairs -> NaN."""
    M = np.full((len(cts), len(cts)), np.nan)
    idx = {c: i for i, c in enumerate(cts)}
    for r in long_df.itertuples(index=False):
        i, j = idx.get(r.ct_i), idx.get(r.ct_j)
        if i is None or j is None:
            continue
        v = getattr(r, value_col)
        M[i, j] = v
        M[j, i] = v
    return M


def normalize(S):
    """S -> correlation. Guards against ~0 diagonal (rare cell types)."""
    d = np.diag(S).astype(float).copy()
    d[~np.isfinite(d) | (d <= 0)] = np.nan
    return S / np.sqrt(np.outer(d, d))


def emit(M, cts, name, path, n_mat=None):
    rows = []
    for i, ci in enumerate(cts):
        for j in range(i, len(cts)):
            rows.append({
                "ct_i": ci, "ct_j": cts[j],
                "value": M[i, j],
                "n_genes": (np.nan if n_mat is None else n_mat[i, j]),
            })
    df = pd.DataFrame(rows)
    df.to_csv(path, sep="\t", index=False)
    print(f"  wrote {os.path.basename(path)}  ({len(df)} pairs)")
    return df


def show(M, cts, title):
    print(f"\n{title}")
    print("        " + "".join(f"{c:>8}" for c in cts))
    for i, c in enumerate(cts):
        print(f"  {c:<6}" + "".join(
            "     nan" if not np.isfinite(M[i, j]) else f"{M[i, j]:8.3f}"
            for j in range(len(cts))))


# Copied from real_data/06_tss_distance/scripts/aggregate_tss_distance_cs_permethod.py
def load_gene_info(path):
    info = {}
    with open(path) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 8:
                continue
            gene_id = p[0]
            chrom = p[1]
            strand = p[5]
            start = int(p[6])
            end = int(p[7])
            tss = start if strand == "+" else end
            info[gene_id] = (chrom, strand, tss)
    return info


def gene_then_stratum_mean(df, keys):
    """Mean v_ij within (gene, *keys, pair), then across genes within keys.

    resid_ij is one k x k per GENE (prior.resid_var), repeated across effects,
    so its within-gene mean is the value itself; across genes it is averaged
    over the same gene set as v_ij, which is what the split-matrix panel needs
    (upper triangle = expression residual correlation over the genes that
    contribute to that stratum, as in Figure 6D over all genes).
    """
    pg = (df.groupby(["gene", *keys, "ct_i", "ct_j"], as_index=False, observed=True)
            .agg(v_ij=("v_ij", "mean"), resid_ij=("resid_ij", "first")))
    return (pg.groupby([*keys, "ct_i", "ct_j"], as_index=False, observed=True)
              .agg(S_ij=("v_ij", "mean"), S_resid=("resid_ij", "mean"),
                   n_genes=("v_ij", "size")))


def offdiag(M):
    iu = np.triu_indices_from(M, k=1)
    return M[iu]


# ------------------------------------------------------------------- load
files = sorted(glob.glob(f"{IN_DIR}/*.covar.tsv"))
if not files:
    sys.exit(f"No *.covar.tsv under {IN_DIR}")
print(f"Reading {len(files):,} per-gene covar files from {IN_DIR}")
cov_all = pd.concat((pd.read_csv(f, sep="\t") for f in files), ignore_index=True)
print(f"  raw rows: {len(cov_all):,}  genes: {cov_all.gene.nunique():,}")

memb = pd.read_csv(MEMB_TSV, sep="\t")
universe = memb[["gene", "effect"]].drop_duplicates()
print(f"  universe (membership TSV): {len(universe):,} effects / "
      f"{universe.gene.nunique():,} genes")

cov_all = cov_all.merge(universe, on=["gene", "effect"], how="inner")
print(f"  after join: {len(cov_all):,} rows  "
      f"{cov_all[['gene', 'effect']].drop_duplicates().shape[0]:,} effects  "
      f"{cov_all.gene.nunique():,} genes")

cts = [c for c in CT_ORDER if c in set(cov_all.ct_i) | set(cov_all.ct_j)]

# ------------------------------------------------------------ --check mode
if CHECK:
    print("\n=== --check: reproduce ct_sharing_matrix.tsv (no filter, no strata) ===")
    agg0 = gene_then_stratum_mean(cov_all, [])
    R0 = normalize(to_matrix(agg0, "S_ij", cts))
    N0 = to_matrix(agg0, "n_genes", cts)
    ref = pd.read_csv(REF_MATRIX, sep="\t")
    R_ref = to_matrix(ref, "value", cts)
    N_ref = to_matrix(ref, "n_genes", cts)
    ok_r = np.allclose(R0, R_ref, atol=1e-12, equal_nan=True)
    ok_n = np.array_equal(np.nan_to_num(N0), np.nan_to_num(N_ref))
    print(f"  max |R - R_ref| = {np.nanmax(np.abs(R0 - R_ref)):.3e}   allclose(1e-12): {ok_r}")
    print(f"  n_genes identical: {ok_n}")
    Rr0 = normalize(to_matrix(agg0, "S_resid", cts))
    rref = pd.read_csv(f"{STAGE}/output/ct_resid_matrix.tsv", sep="\t")
    Rr_ref = to_matrix(rref, "value", cts)
    ok_rr = np.allclose(Rr0, Rr_ref, atol=1e-12, equal_nan=True)
    print(f"  max |R_resid - R_resid_ref| = {np.nanmax(np.abs(Rr0 - Rr_ref)):.3e}   allclose(1e-12): {ok_rr}")
    if not (ok_r and ok_n and ok_rr):
        sys.exit("CHECK FAILED: copied helpers do not reproduce Stage 12")
    print("  CHECK PASSED")
    sys.exit(0)

# -------------------------------------------------- per-effect strata table
print("\n=== Per-effect lead-SNP distance to TSS ===")
info = load_gene_info(GENE_INFO)
eff = memb[["gene", "effect", "top_pip_snp", "top_pip", "k"]].copy()
n_read = len(eff)

m = eff.top_pip_snp.astype(str).str.extract(SNPID_RE)   # groups: chrom, pos
eff["snp_chrom"] = m[0]
eff["pos"] = pd.to_numeric(m[1], errors="coerce")
bad_id = eff.pos.isna()
if bad_id.any():
    print(f"  WARNING {int(bad_id.sum())} effects with unparsable top_pip_snp:")
    print(eff.loc[bad_id, ["gene", "effect", "top_pip_snp"]].to_string(index=False))

eff["strand"] = eff.gene.map(lambda g: info[g][1] if g in info else np.nan)
eff["tss"] = eff.gene.map(lambda g: info[g][2] if g in info else np.nan)
eff["gene_chrom"] = eff.gene.map(lambda g: info[g][0] if g in info else np.nan)

no_info = eff.strand.isna()
dropped_genes = sorted(eff.loc[no_info, "gene"].unique())
print(f"  effects read: {n_read:,}")
print(f"  dropped (gene absent from gene-info): {int(no_info.sum())} effects / "
      f"{len(dropped_genes)} genes: {', '.join(dropped_genes)}")
eff = eff[~no_info & ~bad_id].copy()

chrom_mismatch = (eff.snp_chrom.astype(str) != eff.gene_chrom.astype(str))
if chrom_mismatch.any():
    print(f"  WARNING {int(chrom_mismatch.sum())} effects whose lead-SNP chromosome "
          f"!= gene chromosome (kept; listed):")
    print(eff.loc[chrom_mismatch, ["gene", "effect", "top_pip_snp", "gene_chrom"]]
             .to_string(index=False))

eff["pos"] = eff.pos.astype(int)
eff["tss"] = eff.tss.astype(int)
eff["distance_to_tss"] = np.where(eff.strand == "+", eff.pos - eff.tss, eff.tss - eff.pos)
eff["abs_distance"] = eff.distance_to_tss.abs()

# close = [0, CLOSE_MAX); medium = [CLOSE_MAX, MEDIUM_MAX]; far = (MEDIUM_MAX, inf)
eff["stratum"] = pd.cut(eff.abs_distance, [-np.inf, CLOSE_MAX, MEDIUM_MAX, np.inf],
                        right=False, labels=STRATA).astype(str)
eff.loc[eff.abs_distance == MEDIUM_MAX, "stratum"] = "medium"
eff["pip_pass"] = eff.top_pip > PIP_MIN
eff["primary_pass"] = (eff.effect == 1) if PRIMARY_ONLY else True
if PRIMARY_ONLY:
    print(f"  primary-only: {int(eff.primary_pass.sum()):,} of {len(eff):,} effects are effect == 1")

n_on_close = int((eff.abs_distance == CLOSE_MAX).sum())
n_on_medium = int((eff.abs_distance == MEDIUM_MAX).sum())
print(f"  effects exactly on the {CLOSE_MAX:,} bp boundary: {n_on_close}; "
      f"on the {MEDIUM_MAX:,} bp boundary: {n_on_medium}")
near = ((eff.abs_distance - CLOSE_MAX).abs() <= 1000) | ((eff.abs_distance - MEDIUM_MAX).abs() <= 1000)
print(f"  effects within 1 kb of a boundary (tie-sensitive): {int(near.sum())}")
print(f"  |distance| range: {eff.abs_distance.min():,} .. {eff.abs_distance.max():,} bp")

n_pass_memb = int((memb.top_pip > PIP_MIN).sum())
n_pass = int(eff.pip_pass.sum())
print(f"  top_pip > {PIP_MIN}: {n_pass_memb} in membership TSV, "
      f"{n_pass} after gene-info drop")

# --- lead-SNP tie detection (membership vs sidecar draw) -------------------
side = cov_all[["gene", "effect", "top_pip_snp"]].drop_duplicates()
side = side.rename(columns={"top_pip_snp": "side_top_pip_snp"})
eff = eff.merge(side, on=["gene", "effect"], how="left")
eff["tie_detected"] = eff.side_top_pip_snp.notna() & (eff.side_top_pip_snp != eff.top_pip_snp)
mm = eff.side_top_pip_snp.astype(str).str.extract(SNPID_RE)
alt_pos = pd.to_numeric(mm[1], errors="coerce")
alt_abs = np.abs(np.where(eff.strand == "+", alt_pos - eff.tss, eff.tss - alt_pos))
alt_str = pd.Series(pd.cut(alt_abs, [-np.inf, CLOSE_MAX, MEDIUM_MAX, np.inf],
                           right=False, labels=STRATA).astype(str), index=eff.index)
alt_str[alt_abs == MEDIUM_MAX] = "medium"
eff["alt_stratum"] = np.where(eff.tie_detected, alt_str, eff.stratum)
eff["tie_stratum_flip"] = eff.tie_detected & (eff.alt_stratum != eff.stratum)
n_tie = int(eff.tie_detected.sum())
n_flip = int(eff.tie_stratum_flip.sum())
n_flip_pass = int((eff.tie_stratum_flip & eff.pip_pass).sum())
print(f"  lead-SNP ties detected (membership vs sidecar draw): {n_tie:,}/{len(eff):,} effects")
print(f"    ties straddling a stratum boundary: {n_flip} (of which {n_flip_pass} pass the PIP filter) "
      f"-> DROPPED (stratum undefined)")
if PIP_MIN >= 0.5:
    assert not (eff.tie_detected & eff.pip_pass).any(), \
        "lead-SNP disagreement above PIP 0.5 -- ties should be impossible"

os.makedirs(OUT_DIR, exist_ok=True)
pd.DataFrame({
    "stratum": STRATA,
    "lo": [0, CLOSE_MAX, MEDIUM_MAX],
    "hi": [CLOSE_MAX, MEDIUM_MAX, np.inf],
    "label": [f"< {kb(CLOSE_MAX)} kb", f"{kb(CLOSE_MAX)}\u2013{kb(MEDIUM_MAX)} kb", f"> {kb(MEDIUM_MAX)} kb"],
}).to_csv(f"{OUT_DIR}/strata_def.tsv", sep="\t", index=False)
eff_out = eff[["gene", "effect", "k", "top_pip", "top_pip_snp", "pos", "strand", "tss",
               "distance_to_tss", "abs_distance", "stratum", "pip_pass", "primary_pass",
               "side_top_pip_snp", "tie_detected", "alt_stratum", "tie_stratum_flip"]]
eff_out.to_csv(f"{OUT_DIR}/effect_strata.tsv", sep="\t", index=False)
print(f"  wrote effect_strata.tsv  ({len(eff_out):,} CS-pass effects, all flagged)")

keep = eff.loc[eff.pip_pass & eff.primary_pass & ~eff.tie_stratum_flip,
               ["gene", "effect", "stratum", "top_pip_snp", "top_pip"]]
print(f"\n  strata (top_pip > {PIP_MIN}{', primary only' if PRIMARY_ONLY else ''}):")
for s in STRATA:
    sub = keep[keep.stratum == s]
    print(f"    {s:<7} {len(sub):4d} effects  {sub.gene.nunique():4d} genes")
gene_strata = keep.groupby("gene")["stratum"].nunique()
n_split = int((gene_strata > 1).sum())
print(f"    genes in >1 stratum: {n_split}")
assert keep.groupby(["gene", "effect"])["stratum"].nunique().eq(1).all()
assert len(keep) == sum((keep.stratum == s).sum() for s in STRATA)

# --------------------------------------------------------- covar join
cov = cov_all.merge(keep.rename(columns={"top_pip_snp": "memb_top_pip_snp"}),
                    on=["gene", "effect"], how="inner")
n_eff_cov = cov[["gene", "effect"]].drop_duplicates().shape[0]
print(f"\n  covar rows after PIP filter: {len(cov):,}  effects {n_eff_cov}  "
      f"genes {cov.gene.nunique()}")
assert n_eff_cov == len(keep), f"covar join lost effects: {n_eff_cov} != {len(keep)}"
# After the drop, every remaining tied effect has both draws in the SAME
# stratum, so the stratum is well defined whichever proxy is named.
eff_cov = cov[["gene", "effect"]].drop_duplicates().merge(
    eff[["gene", "effect", "tie_detected", "tie_stratum_flip"]], on=["gene", "effect"])
assert not eff_cov.tie_stratum_flip.any()
print(f"  effects entering the matrices: {len(eff_cov):,} "
      f"({int(eff_cov.tie_detected.sum()):,} with a same-stratum lead-SNP tie)")

# ------------------------------------------------ per-stratum matrices
agg = gene_then_stratum_mean(cov, ["stratum"])
pooled = gene_then_stratum_mean(cov, [])
R_pool = normalize(to_matrix(pooled, "S_ij", cts))
Rr_pool = normalize(to_matrix(pooled, "S_resid", cts))
N_pool = to_matrix(pooled, "n_genes", cts)

# 6D primary matrix, for the printed comparison
ref6d = pd.read_csv(f"{STAGE}/output/ct_panelD.tsv", sep="\t")
R_6d = to_matrix(ref6d, "r_effect", cts)

long_rows, summary_rows = [], []
mats = {}
for s in STRATA:
    a = agg[agg.stratum == s]
    S = to_matrix(a, "S_ij", cts)
    Sr = to_matrix(a, "S_resid", cts)
    N = to_matrix(a, "n_genes", cts)
    R = normalize(S)
    Rr = normalize(Sr)
    mask = N < MIN_N
    np.fill_diagonal(mask, False)
    R_masked = R.copy()
    R_masked[mask] = np.nan
    Rr_masked = Rr.copy()
    Rr_masked[mask] = np.nan
    mats[s] = (R_masked, N, Rr_masked)

    iu = np.triu_indices(len(cts), k=1)
    n_off = N[iu]
    masked_pairs = [f"{cts[i]}-{cts[j]}" for i, j in zip(*iu) if mask[i, j]]
    sub = keep[keep.stratum == s]
    summary_rows.append({
        "stratum": s,
        "n_effects": len(sub),
        "n_genes": sub.gene.nunique(),
        "n_genes_shared_with_other_strata": int(sub.gene.map(gene_strata).gt(1).sum()
                                                if len(sub) else 0),
        "n_pairs_masked": len(masked_pairs),
        "min_n_offdiag": int(np.nanmin(n_off)),
        "median_n_offdiag": float(np.nanmedian(n_off)),
        "max_n_offdiag": int(np.nanmax(n_off)),
        "mean_offdiag_r": float(np.nanmean(offdiag(R_masked))),
        "n_primary": int((sub.effect == 1).sum()),
        "median_top_pip": float(sub.top_pip.median()) if len(sub) else float("nan"),
        "masked_pairs": ";".join(masked_pairs),
    })
    for i, ci in enumerate(cts):
        for j in range(i, len(cts)):
            long_rows.append({
                "stratum": s, "ct_i": ci, "ct_j": cts[j],
                "r_effect": R_masked[i, j], "r_resid": Rr_masked[i, j],
                "S_ij": S[i, j], "S_resid": Sr[i, j],
                "n_genes": int(N[i, j]), "masked": bool(mask[i, j]),
            })
    show(R_masked, cts, f"R_effect [{s}]  (n_effects={len(sub)}, n_genes={sub.gene.nunique()}, "
                        f"min off-diag n={int(np.nanmin(n_off))}, masked={len(masked_pairs)})")
    if masked_pairs:
        print("  masked (n < %d): %s" % (MIN_N, ", ".join(masked_pairs)))

iu = np.triu_indices(len(cts), k=1)
summary_rows.append({
    "stratum": "pooled",
    "n_effects": len(keep),
    "n_genes": keep.gene.nunique(),
    "n_genes_shared_with_other_strata": n_split,
    "n_pairs_masked": 0,
    "min_n_offdiag": int(np.nanmin(N_pool[iu])),
    "median_n_offdiag": float(np.nanmedian(N_pool[iu])),
    "max_n_offdiag": int(np.nanmax(N_pool[iu])),
    "mean_offdiag_r": float(np.nanmean(offdiag(R_pool))),
    "n_primary": int((keep.effect == 1).sum()),
    "median_top_pip": float(keep.top_pip.median()),
    "masked_pairs": "",
})
summary_rows.append({
    "stratum": "dropped_lead_snp_tie_straddles_boundary",
    "n_effects": n_flip_pass,
    "n_genes": int(eff.loc[eff.tie_stratum_flip & eff.pip_pass, "gene"].nunique()),
    "n_genes_shared_with_other_strata": 0, "n_pairs_masked": 0,
    "min_n_offdiag": 0, "median_n_offdiag": 0.0, "max_n_offdiag": 0,
    "mean_offdiag_r": float("nan"),
    "masked_pairs": f"ties detected (two draws disagree) = {n_tie} of {len(eff)} effects; "
                    f"detection covers ~half of two-way ties because the full CS tables are not persisted",
})
summary_rows.append({
    "stratum": "dropped_no_gene_info",
    "n_effects": int(no_info.sum()),
    "n_genes": len(dropped_genes),
    "n_genes_shared_with_other_strata": 0, "n_pairs_masked": 0,
    "min_n_offdiag": 0, "median_n_offdiag": 0.0, "max_n_offdiag": 0,
    "mean_offdiag_r": float("nan"), "masked_pairs": ";".join(dropped_genes),
})

# ----------------------------------------------------------------- output
print("\nOutputs:")
pd.DataFrame(long_rows).to_csv(f"{OUT_DIR}/ct_sharing_stratified_long.tsv",
                               sep="\t", index=False)
print(f"  wrote ct_sharing_stratified_long.tsv  ({len(long_rows)} rows)")
emit(R_pool, cts, "pooled", f"{OUT_DIR}/ct_sharing_stratified_pooled.tsv", N_pool)
emit(Rr_pool, cts, "pooled_resid", f"{OUT_DIR}/ct_resid_stratified_pooled.tsv", N_pool)
pd.DataFrame(summary_rows).to_csv(f"{OUT_DIR}/ct_sharing_stratified_summary.tsv",
                                  sep="\t", index=False)
print("  wrote ct_sharing_stratified_summary.tsv")

# ------------------------------------------------------------- validation
print("\n=== VALIDATION ===")
# 1. algebraic identity: sum_s S_sum_s / sum_s n_s == per-(gene,stratum) pooled S
pg = (cov.groupby(["gene", "stratum", "ct_i", "ct_j"], as_index=False)["v_ij"].mean())
pooled_gs = pg.groupby(["ct_i", "ct_j"], as_index=False).agg(S_ij=("v_ij", "mean"))
S_gs = to_matrix(pooled_gs, "S_ij", cts)
S_sum = np.zeros_like(S_gs)
N_sum = np.zeros_like(S_gs)
for s in STRATA:
    a = agg[agg.stratum == s]
    S_s = to_matrix(a, "S_ij", cts)
    N_s = to_matrix(a, "n_genes", cts)
    S_sum += np.nan_to_num(S_s * N_s)
    N_sum += np.nan_to_num(N_s)
ident = np.nanmax(np.abs(S_sum / N_sum - S_gs))
print(f"  [1] strata recombine to per-(gene,stratum) pooled S: max diff {ident:.3e}  "
      f"{'OK' if ident < 1e-9 else 'FAIL'}")
print(f"      (per-gene pooled differs slightly because {n_split} genes span strata)")

# 2. every stratum has all cell types on the diagonal
for s in STRATA:
    R, N, _ = mats[s]
    print(f"  [2] {s:<7} diag n_genes: min {int(np.nanmin(np.diag(N)))}  "
          f"all finite: {np.isfinite(np.diag(R)).all()}")

# 3. comparison to 6D primary matrix over unmasked off-diagonal pairs
for s in STRATA + ["pooled"]:
    R = mats[s][0] if s != "pooled" else R_pool
    a, b = offdiag(R), offdiag(R_6d)
    ok = np.isfinite(a) & np.isfinite(b)
    r = np.corrcoef(a[ok], b[ok])[0, 1]
    print(f"  [3] {s:<7} vs 6D primary: pearson over {int(ok.sum())} pairs = {r:.3f}  "
          f"max |diff| = {np.nanmax(np.abs(a[ok] - b[ok])):.3f}  "
          f"mean r = {np.nanmean(a):.3f} (6D {np.nanmean(b):.3f})")

# 4. primary-only, no PIP filter: the pooled matrix is the 6D estimator on the
#    6D effect set minus the effects this script drops (boundary-straddling
#    lead-SNP ties, genes absent from gene-info), so it must sit very close to
#    ct_panelD.tsv. Printed always; asserted only for that configuration.
if PRIMARY_ONLY and PIP_MIN == 0:
    d = np.nanmax(np.abs(R_pool - R_6d))
    n_6d = ref6d[["ct_i"]].shape[0]  # rows, not genes; the gene count is in the 6D stats
    print(f"  [4] primary-only pooled vs 6D ct_panelD: max |diff| = {d:.3e} over "
          f"{len(keep):,} effects (6D uses all primary effects incl. the "
          f"{n_flip_pass + int(no_info.sum())} dropped here)")
    # Observed 2026-09-12: 1.06e-2 with Pearson 1.000 -- the 84 dropped effects
    # (79 boundary-straddling ties + 5 no-gene-info) are 2.7% of the primary set.
    assert d < 2e-2, f"primary-only pooled matrix deviates from 6D by {d:.3e}"

print("\nDone.")
