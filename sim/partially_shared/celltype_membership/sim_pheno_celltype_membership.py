#! /usr/bin/env python

# Cell-type-membership recovery sim (c-out-of-k validation).
#
# Forked from `scfm_analysis/sim/sim_pheno_sweep_shared.py`. Differences:
#   - scFM-only: drops mvSuSiE / SuSiE / CAFEH calls. Per-method PIP / CS-size /
#     coverage / FDP are already produced by sweep_c_final under the
#     `sim_partially_shared.md` rerun; this driver only feeds the membership
#     follow-up.
#   - Forces `prior_covar_filter=None` so every effect's `V_l` survives intact
#     (`pcf=0.8 max_diag` overwrites filtered V_l with a placeholder, which
#     would corrupt the leading eigenvector). Same divergence rationale as
#     `real_data/04_entropy/scripts/run_scfm_entropy.py`.
#   - For each effect l, eigendecompose `V_l = result.prior.var_b[l]`, take
#     the top eigenvector u_1, compute squared loadings p_i, binarize with
#     `m_i = 1 iff p_i >= 1/(2k)`, and record `n_active_CT = sum(m_i)`.
#   - Records the truth row (simulated c, set {0..c-1}) per replicate.

import argparse as ap
import sys

import numpy as np
import pandas as pd

import jax
import jax.numpy as jnp
import jax.random as rdm
import warnings
from jax.typing import ArrayLike

import helper_function as hf
from scfm.infer import finemap

# Cross-method per-cell-type activity (cell-type-FDP extension): SuSiE is
# scored from per-CT finemap CSs; CAFEH from its built-in active-tissue matrix.
# Both live in ctact_lib so the X/Y-only rerun (ctact_cs_from_xy.py) matches.
from ctact_lib import (susie_cs_activity, cafeh_cs_activity, union_activity,
                       activity_rows, gene_rows, write_cs_table)

jax.config.update("jax_enable_x64", True)
jax.config.update("jax_default_matmul_precision", "highest")


def one_hot(idx, p):
    return jnp.where(jnp.arange(p) == idx, 1, 0)


def sim_pheno(X: ArrayLike, L: int, k: int, c: int,
              rho_g: float, rho_y: float, h2g: ArrayLike, png_key):
    """c-out-of-k partial-shared phenotype generator (matches sim_pheno_sweep_shared.py)."""
    png_key, gamma_k, beta_k, r_key = rdm.split(png_key, num=4)

    N, p = X.shape
    I = jnp.eye(c)
    J = jnp.ones((c, c))
    sp_h2g = h2g[:c] / L
    sqrt_h2 = jnp.sqrt(sp_h2g)
    S_G = sp_h2g * I + rho_g * jnp.outer(sqrt_h2, sqrt_h2) * (J - I)

    vmap_one_hot_local = jax.vmap(one_hot, (0, None))
    choices = rdm.choice(gamma_k, p, shape=(L,), replace=False)
    gamma = vmap_one_hot_local(choices, p)

    beta_c  = rdm.multivariate_normal(beta_k, jnp.zeros(c), S_G, shape=(L,))
    beta_nc = jnp.zeros((L, k - c))
    beta = jnp.concatenate([beta_c, beta_nc], axis=1)

    B = gamma.T @ beta
    G = X @ B

    s2g = jnp.std(G, axis=0)
    epsilon = jnp.finfo(jnp.float32).eps
    scale = jnp.sqrt(h2g) / (s2g + epsilon)

    Iy = jnp.eye(k)
    Jy = jnp.ones((k, k))
    sqt_diff = jnp.sqrt(jnp.ones(k) - h2g)
    S_y = (sqt_diff ** 2) * Iy + (rho_y) * jnp.outer(sqt_diff, sqt_diff) * (Jy - Iy)

    resid = rdm.multivariate_normal(r_key, jnp.zeros(k), S_y, shape=(N,))
    Y = G * scale + resid
    return Y, choices, png_key


def main(args):
    argp = ap.ArgumentParser(
        description="c-out-of-k cell-type-membership recovery sim (scFM-only)"
    )
    argp.add_argument("IDX", type=str, help="Input file index")
    argp.add_argument("N", type=int, help="Sample size")
    argp.add_argument("L", type=int, help="Number of shared effects")
    argp.add_argument("k", type=int, help="Number of cell types")
    argp.add_argument("c", type=int, help="Number of CTs with shared causal effects")
    argp.add_argument("rho_g", type=float, help="Genetic correlation")
    argp.add_argument("rho_y", type=float, help="Residual correlation")
    argp.add_argument("h2g_string", type=str, help="Heritability array '[x,x,...]'")
    argp.add_argument("seed", type=int, help="Random seed")
    argp.add_argument("Line", type=int, help="Parameter line index")
    argp.add_argument("sweep_tag", type=str, help="Sweep identifier")

    args = argp.parse_args(args)

    IDX = args.IDX
    N = args.N
    L = args.L
    k = args.k
    c = args.c
    rho_g = args.rho_g
    rho_y = args.rho_y
    h2g_string = args.h2g_string.strip("[]")
    h2g_array = [float(num) for num in h2g_string.split(",")]
    h2g = jnp.array(h2g_array)
    h2g_string_f = h2g_string.replace(",", "_").replace(" ", "")
    seed = args.seed
    Line = args.Line
    sweep_tag = args.sweep_tag

    gene = IDX.split("/")[-1]

    key = rdm.PRNGKey(seed)
    png_key, x_key = rdm.split(key)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")

    L_chol, LD, mu = hf._gen_ld(IDX)
    X = hf.sim_geno(L_chol, N, x_key)
    L = args.L

    pheno, selector, png_key = sim_pheno(X, L, k, c, rho_g, rho_y, h2g, png_key)
    selector_np = np.array(selector)

    prefix = f"{IDX}_{N}_{L}_{k}_{c}_{rho_g}_{rho_y}_{h2g_string_f}_{seed}.{sweep_tag}"

    # Persist X/Y so the companion R leg (run_ctact_mvsusie_case.r) can fit
    # mvSuSiE + CASE on the SAME genotype/phenotype. Only needed for the
    # cell-type-FDR extension (sweep_tag 'ctfdr'); the original scFM-only
    # membership run had no R leg and did not write these.
    np.savetxt(f"{prefix}.X.sim.tsv", np.array(X), delimiter="\t", fmt="%f")
    np.savetxt(f"{prefix}.Y.sim.tsv", np.array(pheno), delimiter="\t", fmt="%f")

    # scFM finemap with V_l-preserving config (no prior_covar_filter).
    # check_null_threshold=0 is the package default post-fix; pass explicitly
    # for clarity per MASTER §2.
    result = finemap(pheno, X, L,
                     prior_covar_filter=None,
                     check_null_threshold=0)

    # Per-effect top-PIP SNP from result.cs (empty if no CS for this CSIndex).
    top_snp_by_effect = {}
    top_pip_by_effect = {}
    if result.cs is not None and len(result.cs) > 0:
        cs = result.cs.copy()
        cs["alpha"] = cs["alpha"].astype(float)
        leads = cs.loc[cs.groupby("CSIndex")["alpha"].idxmax()]
        for _, row in leads.iterrows():
            l_idx = int(row["CSIndex"]) - 1   # CSIndex is 1-based
            top_snp_by_effect[l_idx] = int(row["SNPIndex"])
            top_pip_by_effect[l_idx] = float(row["alpha"])

    # Per-effect alpha-weighted LFSR vector (shape (k,)) from result.cs_lfsr.
    # cs_lfsr has columns CSIndex + celltype1..celltype{k}; one row per CS.
    # Effects without a CS are absent from this table → fill with NaN.
    LFSR_THR = 0.05
    lfsr_by_effect = {}
    if result.cs_lfsr is not None and len(result.cs_lfsr) > 0:
        cs_lfsr_df = result.cs_lfsr.copy()
        ct_cols = [f"celltype{i + 1}" for i in range(k)]
        for _, row in cs_lfsr_df.iterrows():
            l_idx = int(row["CSIndex"]) - 1
            lfsr_by_effect[l_idx] = np.array(
                [float(row[c]) for c in ct_cols], dtype=float
            )

    # Truth set: causal CTs are the first c indices by sim convention.
    truth_set = set(range(c))

    # scFM CTI active-cell-type set, pooled over CS-pass effects (the cell-type
    # identifier figure scores membership per replicate, not per effect).
    scfm_active = np.zeros(k, dtype=int)
    scfm_cs = []   # per-CS (effect) membership vectors, for the per-CS FDP table

    rows = []
    for l in range(L):
        cov = np.array(result.prior.var_b[l])

        # Eigendecomposition: eigh returns ascending → top is last column.
        eigvals, eigvecs = np.linalg.eigh(cov)
        u1 = eigvecs[:, -1]

        p_loadings = u1 ** 2
        p_sum = float(p_loadings.sum())
        if p_sum > 0:
            p_loadings = p_loadings / p_sum

        # SCORE-FIX candidate (for the CTI rank-1-ceiling follow-up, see
        # prototype_cti_ipr.py / combine_celltype_membership_main.R).
        # p_i above is the squared loading of the TOP eigenvector only — a
        # rank-1 summary that cannot spread across many active CTs, so the
        # recovered count under-shoots at large c. The per-CT marginal effect
        # variance diag(V_l)[i] = sum_r lambda_r * U[i,r]^2 aggregates ALL
        # eigen-directions weighted by their eigenvalue; q_i is its
        # trace-normalized version (sums to 1, directly comparable to p_i).
        # Emitting it here means a single rerun gives a score that can fix
        # both the large-c undershoot and the Panel-B PR curve.
        diag_v = np.diag(cov).astype(float)
        tr = float(diag_v.sum())
        q_loadings = diag_v / tr if tr > 0 else np.zeros_like(diag_v)

        # Membership: m_i = 1 iff p_i >= 1/(2k). Per real-data Stage 06 §Phase-2.
        p_thr = 1.0 / (2.0 * k)
        m = (p_loadings >= p_thr).astype(int)
        n_active_CT = int(m.sum())

        # Normalized Shannon entropy on p (sanity).
        p_pos = p_loadings[p_loadings > 0]
        H_tilde = float(-np.sum(p_pos * np.log(p_pos)) / np.log(k)) if k > 1 else float("nan")

        recovered_set = set(int(i) for i in np.where(m == 1)[0])
        inter = recovered_set & truth_set
        n_inter = len(inter)
        set_jaccard = (
            n_inter / len(recovered_set | truth_set)
            if (recovered_set | truth_set) else float("nan")
        )
        set_precision = (
            n_inter / len(recovered_set)
            if recovered_set else float("nan")
        )
        set_recall = n_inter / len(truth_set) if truth_set else float("nan")
        false_positive_CTs = int(sum(1 for i in recovered_set if i not in truth_set))
        false_negative_CTs = int(sum(1 for i in truth_set    if i not in recovered_set))

        has_cs = l in top_snp_by_effect
        top_pip_snp = top_snp_by_effect.get(l, "")
        top_pip     = top_pip_by_effect.get(l, float("nan"))
        causal_snp_for_effect = int(selector_np[l])
        cs_captures_truth = bool(has_cs and (top_pip_snp == causal_snp_for_effect))

        # Pool scFM CTI membership over CS-pass effects (rejected effects do
        # not contribute active cell types).
        if has_cs:
            scfm_active = np.maximum(scfm_active, m)
            scfm_cs.append((str(l + 1), m.copy()))

        # LFSR-based active-CT call (rule: m_lfsr_i = 1 iff lfsr_i <= 0.05).
        # If no CS for this effect, all LFSR values are NaN and the rule is
        # vacuously inactive (m_lfsr_i = 0 for all i).
        lfsr_vec = lfsr_by_effect.get(l, np.full(k, np.nan, dtype=float))
        m_lfsr = np.zeros(k, dtype=int)
        if has_cs:
            m_lfsr = (lfsr_vec <= LFSR_THR).astype(int)
        n_active_lfsr = int(m_lfsr.sum())

        recovered_set_lfsr = set(int(i) for i in np.where(m_lfsr == 1)[0])
        inter_lfsr = recovered_set_lfsr & truth_set
        n_inter_lfsr = len(inter_lfsr)
        union_lfsr = recovered_set_lfsr | truth_set
        set_jaccard_lfsr = (
            n_inter_lfsr / len(union_lfsr) if union_lfsr else float("nan")
        )
        set_precision_lfsr = (
            n_inter_lfsr / len(recovered_set_lfsr)
            if recovered_set_lfsr else float("nan")
        )
        set_recall_lfsr = (
            n_inter_lfsr / len(truth_set) if truth_set else float("nan")
        )

        row = {
            "Gene":      gene,
            "locus":     gene,
            "N":         N,
            "L":         L,
            "k":         k,
            "c":         c,
            "rho_g":     rho_g,
            "rho_y":     rho_y,
            "h2g":       str(h2g_array),
            "seed":      seed,
            "Line":      Line,
            "effect":    l + 1,
            "has_cs":    int(has_cs),
            "top_pip_snp":          top_pip_snp,
            "top_pip":              top_pip,
            "causal_snp":           causal_snp_for_effect,
            "cs_captures_truth":    int(cs_captures_truth),
            "n_active_CT":          n_active_CT,
            "H_tilde":              H_tilde,
            "n_active_minus_c":     n_active_CT - c,
            "set_jaccard":          set_jaccard,
            "set_precision":        set_precision,
            "set_recall":           set_recall,
            "false_positive_CTs":   false_positive_CTs,
            "false_negative_CTs":   false_negative_CTs,
            "n_active_lfsr":        n_active_lfsr,
            "n_active_lfsr_minus_c": n_active_lfsr - c,
            "set_jaccard_lfsr":     set_jaccard_lfsr,
            "set_precision_lfsr":   set_precision_lfsr,
            "set_recall_lfsr":      set_recall_lfsr,
        }
        for i in range(k):
            row[f"m_{i}"] = int(m[i])
        for i in range(k):
            row[f"p_{i}"] = float(p_loadings[i])
        # diag(V_l) score-fix candidate: raw per-CT marginal variance and its
        # trace-normalized form. Unused by the shipped rule; consumed by the
        # CTI score-fix follow-up after a rerun.
        for i in range(k):
            row[f"diagv_{i}"] = float(diag_v[i])
        for i in range(k):
            row[f"q_{i}"] = float(q_loadings[i])
        for i in range(k):
            row[f"m_lfsr_{i}"] = int(m_lfsr[i])
        for i in range(k):
            row[f"lfsr_{i}"] = float(lfsr_vec[i])
        rows.append(row)

    df = pd.DataFrame(rows)
    out_path = f"{prefix}.celltype_membership.tsv"
    df.to_csv(out_path, sep="\t", index=False)
    print(f"Wrote {out_path}  rows={len(df)}  L={L}  c={c}  k={k}")

    # =====================================================================
    # Cross-method per-cell-type activity (cell-type-FDR figure).
    # scFM CTI active set (scfm_active) is the eigenvector-membership union
    # computed above. Here we add the per-CT SuSiE and CAFEH calls on the SAME
    # pheno/X; mvSuSiE + CASE are produced by the companion R leg
    # (run_ctact_mvsusie_case.r) on this prefix's X/Y. Truth = first c CTs.
    # =====================================================================

    # SuSiE: per-cell-type independent finemap; each CS's active set is its
    # one cell type. CAFEH: each purity-retained (> 0.5) component is a CS;
    # active iff cafeh.active[t, comp] > 0.5. See ctact_lib.py.
    susie_cs = susie_cs_activity(pheno, X, L, k)
    cafeh_cs = cafeh_cs_activity(X, pheno, L, k)
    susie_active = union_activity(susie_cs, k)
    cafeh_active = union_activity(cafeh_cs, k)

    act_meta = {
        "Gene": gene, "locus": gene, "N": N, "L": L, "k": k, "c": c,
        "rho_g": rho_g, "rho_y": rho_y, "h2g": str(h2g_array),
        "seed": seed, "Line": Line,
    }

    # Gene-level union table (one row per method x cell type) -> per-gene power.
    act_rows = (gene_rows(act_meta, "scfm", scfm_active, k)
                + gene_rows(act_meta, "susie", susie_active, k)
                + gene_rows(act_meta, "cafeh", cafeh_active, k))
    act_path = f"{prefix}.ct_activity.tsv"
    pd.DataFrame(act_rows).to_csv(act_path, sep="\t", index=False)
    print(f"Wrote {act_path}  methods=scfm,susie,cafeh  k={k}")

    # Per-CS table (one row per method x cs x cell type) -> per-CS FDP
    # (MASTER §9.1, 2026-09-23). scFM cs_id = effect index of CS-pass effects.
    cs_rows = (activity_rows(act_meta, "scfm", scfm_cs, k)
               + activity_rows(act_meta, "susie", susie_cs, k)
               + activity_rows(act_meta, "cafeh", cafeh_cs, k))
    cs_path = f"{prefix}.ct_activity_cs.tsv"
    write_cs_table(cs_path, cs_rows)
    print(f"Wrote {cs_path}  n_cs scfm={len(scfm_cs)} susie={len(susie_cs)} "
          f"cafeh={len(cafeh_cs)}")


if __name__ == "__main__":
    main(sys.argv[1:])
