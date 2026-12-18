"""Stage 08 -- cross-cell-type sharing structure of causal effects.

Aggregates the per-gene V_l dumps from run_scfm_entropy.py's covar sidecar
into cell-type x cell-type correlation matrices (Figure 5 panels D/E).

WHY THIS IS AN ACROSS-GENE QUANTITY
-----------------------------------
scFM's EB step sets prior.var_b[l] = sum_j alpha_lj (mu_lj mu_lj^T + Sigma_lj),
i.e. V_l IS the posterior second moment of effect l. That matrix is rank-1 in
practice (median lambda_1/trace = 0.9995 over CS-pass effects), so

    V_l[i,j] / sqrt(V_l[i,i] V_l[j,j]) = sign(u_i u_j) = +/-1

carries no magnitude information -- a cell type with p_i = 0.003 still
"correlates" 0.94 with everything. One gene gives ONE point in R^k; the
correlation only exists across genes:

    V_g    = mean over that gene's CS-pass effects of V_l
    S[i,j] = mean over genes containing BOTH i and j of V_g[i,j]
    R[i,j] = S[i,j] / sqrt(S[i,i] S[j,j])

Averaging V_g IS running the correlation down the columns of a table whose
rows are per-gene effect vectors b_g (since V_g = b_g b_g^T).

SIGN AMBIGUITY -- USE THE UNCENTERED SECOND MOMENT
--------------------------------------------------
u_g is defined only up to a global sign (lambda u u^T = lambda (-u)(-u)^T).
The within-row product b_gi*b_gj is sign-invariant, but a COLUMN MEAN is not.
So we use the uncentered second moment throughout -- which mean_g(V_g) gives
for free. Building an N x k table and calling np.corrcoef (which centers)
would produce garbage. Same applies to the bbar sensitivity.

UNIVERSE
--------
Inner-joined against real_data/04_entropy/output/effect_celltype_membership.tsv
on (gene, effect). That file is already the CS-pass, L=10-clone-deduped set
(3,782 effects / 3,139 genes) driving Figure 5 panels A/B/C, so the join
guarantees the same universe rather than reimplementing the dedup rule.
"""

import glob
import os
import sys

import numpy as np
import pandas as pd

ROOT = "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
IN_DIR = sys.argv[1] if len(sys.argv) > 1 else f"{ROOT}/real_data/08_ct_sharing/output/per_gene"
OUT_DIR = sys.argv[2] if len(sys.argv) > 2 else f"{ROOT}/real_data/08_ct_sharing/output"
MEMB_TSV = f"{ROOT}/real_data/04_entropy/output/effect_celltype_membership.tsv"

# Canonical display order (lymphoid -> myeloid), matches compute_membership.py:31
CT_ORDER = ["T4", "T8", "NK", "Plasma", "BMem", "BIN", "MonoC", "MonoNC", "DC"]


# ----------------------------------------------------------------- helpers
def spearman(a, b):
    """Spearman rho without a scipy dependency."""
    a = pd.Series(a).rank().to_numpy()
    b = pd.Series(b).rank().to_numpy()
    a = a - a.mean()
    b = b - b.mean()
    d = np.sqrt((a ** 2).sum() * (b ** 2).sum())
    return float((a * b).sum() / d) if d > 0 else float("nan")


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


# ------------------------------------------------------------------- load
files = sorted(glob.glob(f"{IN_DIR}/*.covar.tsv"))
if not files:
    sys.exit(f"No *.covar.tsv under {IN_DIR}")
print(f"Reading {len(files):,} per-gene covar files from {IN_DIR}")
cov = pd.concat((pd.read_csv(f, sep="\t") for f in files), ignore_index=True)
print(f"  raw rows: {len(cov):,}  genes: {cov.gene.nunique():,}")

memb = pd.read_csv(MEMB_TSV, sep="\t")
universe = memb[["gene", "effect"]].drop_duplicates()
print(f"  universe (membership TSV): {len(universe):,} effects / "
      f"{universe.gene.nunique():,} genes")

cov = cov.merge(universe, on=["gene", "effect"], how="inner")
n_eff = cov[["gene", "effect"]].drop_duplicates().shape[0]
n_gene = cov.gene.nunique()
print(f"  after join: {len(cov):,} rows  {n_eff:,} effects  {n_gene:,} genes")

# ------------------------------------------- within-gene, then across-gene
# bb_ij = bbar_i * bbar_j -- uncentered, so per-gene sign cancels.
cov["bb_ij"] = cov["bbar_i"] * cov["bbar_j"]

per_gene = (cov.groupby(["gene", "ct_i", "ct_j"], as_index=False)
               .agg(v_ij=("v_ij", "mean"),
                    resid_ij=("resid_ij", "first"),
                    bb_ij=("bb_ij", "mean")))

# per-gene trace, for the unit-trace-scaled variant
tr = (per_gene[per_gene.ct_i == per_gene.ct_j]
      .groupby("gene", as_index=False)["v_ij"].sum()
      .rename(columns={"v_ij": "gene_trace"}))
per_gene = per_gene.merge(tr, on="gene", how="left")
per_gene["v_scaled"] = np.where(per_gene.gene_trace > 0,
                                per_gene.v_ij / per_gene.gene_trace, np.nan)

agg = (per_gene.groupby(["ct_i", "ct_j"], as_index=False)
               .agg(S_ij=("v_ij", "mean"),
                    S_scaled=("v_scaled", "mean"),
                    S_resid=("resid_ij", "mean"),
                    S_bb=("bb_ij", "mean"),
                    n_genes=("v_ij", "size")))

cts = [c for c in CT_ORDER if c in set(agg.ct_i) | set(agg.ct_j)]
N = to_matrix(agg, "n_genes", cts)
R_raw = normalize(to_matrix(agg, "S_ij", cts))
R_scaled = normalize(to_matrix(agg, "S_scaled", cts))
R_resid = normalize(to_matrix(agg, "S_resid", cts))
R_bb = normalize(to_matrix(agg, "S_bb", cts))

# primary (effect 1) vs secondary (effect >= 2)
def subset_matrix(df):
    pg = (df.groupby(["gene", "ct_i", "ct_j"], as_index=False)["v_ij"].mean())
    a = pg.groupby(["ct_i", "ct_j"], as_index=False).agg(
        S_ij=("v_ij", "mean"), n_genes=("v_ij", "size"))
    return normalize(to_matrix(a, "S_ij", cts)), to_matrix(a, "n_genes", cts)

R_prim, N_prim = subset_matrix(cov[cov.effect == 1])
sec = cov[cov.effect >= 2]
R_sec, N_sec = (subset_matrix(sec) if len(sec) else (None, None))

# Panel D is built on the PRIMARY credible set only -- effect 1, one per eGene
# (all 3,139 scFM eGenes have a CS-pass effect at index 1, and scFM's
# _reorder_l sorts effects by ||V_l||_F so effect 1 is the largest-norm one).
#
# R_resid needs no separate primary restriction: resid_ij is one k x k per
# GENE, not per effect, and every gene contributes an effect 1, so the gene set
# behind each pair is identical either way. R_resid is reused as-is.

# ----------------------------------------------------------------- output
os.makedirs(OUT_DIR, exist_ok=True)
print("\nOutputs:")
emit(R_raw, cts, "sharing", f"{OUT_DIR}/ct_sharing_matrix.tsv", N)
emit(R_scaled, cts, "sharing_scaled", f"{OUT_DIR}/ct_sharing_matrix_scaled.tsv", N)
emit(R_resid, cts, "resid", f"{OUT_DIR}/ct_resid_matrix.tsv", N)
emit(R_bb, cts, "bbar", f"{OUT_DIR}/ct_bbar_matrix.tsv", N)
emit(R_prim, cts, "primary", f"{OUT_DIR}/ct_sharing_primary.tsv", N_prim)
if R_sec is not None:
    emit(R_sec, cts, "secondary", f"{OUT_DIR}/ct_sharing_secondary.tsv", N_sec)

# Tidy single input for the Figure 5D plotter: both triangles in one table so
# the plotting script never has to re-derive the R_resid equivalence above.
panel_rows = []
for i, ci in enumerate(cts):
    for j in range(i, len(cts)):
        panel_rows.append({
            "ct_i": ci, "ct_j": cts[j],
            "r_effect": R_prim[i, j],
            "r_resid": R_resid[i, j],
            "n_genes": N_prim[i, j],
        })
panel = pd.DataFrame(panel_rows)
panel.to_csv(f"{OUT_DIR}/ct_panelD.tsv", sep="\t", index=False)
print(f"  wrote ct_panelD.tsv  ({len(panel)} pairs, primary CS only)")

gene_sum = (per_gene[per_gene.ct_i == per_gene.ct_j]
            .groupby("gene", as_index=False)
            .agg(k=("ct_i", "size"), gene_trace=("gene_trace", "first")))
n_cs = cov.groupby("gene")["effect"].nunique().rename("n_cs_pass").reset_index()
gene_sum = gene_sum.merge(n_cs, on="gene", how="left")
gene_sum.to_csv(f"{OUT_DIR}/per_gene_covar_summary.tsv", sep="\t", index=False)
print(f"  wrote per_gene_covar_summary.tsv  ({len(gene_sum):,} genes)")

# sharing modes: eigen-decomposition of R_raw
ev_ok = np.isfinite(R_raw).all()
if ev_ok:
    w, V = np.linalg.eigh(R_raw)
    order = np.argsort(w)[::-1]
    w, V = w[order], V[:, order]
    eig_rows = []
    for m in range(len(cts)):
        for i, c in enumerate(cts):
            eig_rows.append({"mode": m + 1, "eigenvalue": w[m],
                             "var_explained": w[m] / w.sum(),
                             "cell_type": c, "loading": V[i, m]})
    pd.DataFrame(eig_rows).to_csv(f"{OUT_DIR}/ct_sharing_eigen.tsv",
                                  sep="\t", index=False)
    print(f"  wrote ct_sharing_eigen.tsv")

# ------------------------------------------------------------- validation
print("\n" + "=" * 66)
print("VALIDATION")
print("=" * 66)

print(f"\n[1] Universe: {n_eff:,} effects / {n_gene:,} genes "
      f"(expect 3,782 / 3,139)  -> "
      f"{'PASS' if (n_eff, n_gene) == (3782, 3139) else 'MISMATCH'}")

t = gene_sum.gene_trace.dropna().sort_values(ascending=False)
top1 = t.head(max(1, int(np.ceil(0.01 * len(t))))).sum() / t.sum()
print(f"\n[2] Trace concentration: top 1% of genes carry {100*top1:.1f}% of "
      f"sum(trace(V_g))  -> {'PASS' if top1 <= 0.25 else 'USE R_scaled AS HEADLINE'}")

if ev_ok:
    print(f"\n[3] PSD of R_raw: eigenvalues "
          f"{np.array2string(w, precision=3, floatmode='fixed')}")
    print(f"    min = {w.min():.4f}  -> "
          f"{'PASS' if w.min() >= -1e-8 else 'NOT PSD, use Matrix::nearPD before hclust'}")
    print("\n    Sharing modes (top 3):")
    for m in range(min(3, len(cts))):
        load = "  ".join(f"{c}:{V[i, m]:+.2f}" for i, c in enumerate(cts))
        print(f"      mode {m+1}  ({100*w[m]/w.sum():.1f}% var)  {load}")

# phi preflight comparison
m_cols = [f"m_{c}" for c in cts]
pres = cov.groupby("gene")["ct_i"].apply(lambda s: set(s)).to_dict()
mm = memb[memb.gene.isin(pres)].copy()
phi_rows = []
for i, ci in enumerate(cts):
    for j in range(i + 1, len(cts)):
        cj = cts[j]
        keep = mm.gene.map(lambda g: ci in pres.get(g, ()) and cj in pres.get(g, ()))
        sub = mm[keep]
        if len(sub) < 30:
            continue
        a = sub[f"m_{ci}"].to_numpy()
        b = sub[f"m_{cj}"].to_numpy()
        n, sa, sb, sab = len(a), a.sum(), b.sum(), (a * b).sum()
        den = np.sqrt(sa * sb * (n - sa) * (n - sb))
        if den <= 0:
            continue
        phi_rows.append({"ct_i": ci, "ct_j": cj,
                         "phi": (sab * n - sa * sb) / den,
                         "R_raw": R_raw[i, j]})
phi_df = pd.DataFrame(phi_rows)
if len(phi_df) >= 10:
    rho = spearman(phi_df.phi, phi_df.R_raw)
    print(f"\n[4] phi-vs-R_raw agreement over {len(phi_df)} pairs: "
          f"Spearman rho = {rho:.3f}  -> {'PASS' if rho >= 0.6 else 'FAIL -- diagnose before plotting'}")
    print("\n    Largest R_raw pairs:")
    for r in phi_df.sort_values("R_raw", ascending=False).head(6).itertuples(index=False):
        print(f"      {r.ct_i:>6}-{r.ct_j:<6}  R={r.R_raw:+.3f}  phi={r.phi:+.3f}")
    print("    Most negative R_raw pairs:")
    for r in phi_df.sort_values("R_raw").head(4).itertuples(index=False):
        print(f"      {r.ct_i:>6}-{r.ct_j:<6}  R={r.R_raw:+.3f}  phi={r.phi:+.3f}")

show(N, cts, "n_genes per pair (pairwise-complete denominators):")
show(R_raw, cts, "R_raw -- effect-sharing correlation (Panel D):")
show(R_resid, cts, "R_resid -- residual/expression correlation (Panel E control):")
print()
