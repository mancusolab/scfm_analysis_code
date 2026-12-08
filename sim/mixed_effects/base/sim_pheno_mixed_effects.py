#! /usr/bin/env python

# Mixed-effects simulation: shared + CTS effects with oracle L_infer = L_true.
#
# Forked from sim_pheno_misp_L_scfm.py but:
#   - uses the mixed shared + CTS phenotype generator from sim_pheno_pruning_updated.py
#   - sets L_infer = L_true (= n_shared + n_cts)
#   - runs scFM with max_diag filter at threshold 0.3
#   - emits a `causal_type` column in the PIP output so the R plotting script
#     can split the PIP panel by shared vs CTS causals.

import argparse as ap
import sys
import os
import time
import pandas as pd
import numpy as np

from cafeh.cafeh_genotype import fit_cafeh_genotype
from cafeh.model_queries import summary_table
import jax
import jax.numpy as jnp
import jax.random as rdm
import warnings
from jax.typing import ArrayLike

import helper_function as hf
from scfm.infer import finemap

jax.config.update("jax_enable_x64", True)
jax.config.update("jax_default_matmul_precision", "highest")


def make_pip(alpha):
    pip = -jnp.expm1(jnp.sum(jnp.log1p(-alpha), axis=0))
    return pip


def sim_pheno(X: ArrayLike, k: int, n_shared: int, n_cts: int,
              rho_g: float, rho_y: float, h2g: ArrayLike, png_key):
    """
    Simulate phenotypes with n_shared shared effects + n_cts truly
    cell-type-specific effects. Identical to sim_pheno_pruning_updated.py,
    but returns shared and CTS causal indices separately so callers can
    label them.
    """
    png_key, gamma_k, beta_k, r_key = rdm.split(png_key, num=4)

    N, p = X.shape
    L_true = n_shared + n_cts

    I = jnp.eye(k)
    J = jnp.ones((k, k))
    sp_h2g = h2g / L_true
    sqrt_h2 = jnp.sqrt(sp_h2g)
    S_G = sp_h2g * I + rho_g * jnp.outer(sqrt_h2, sqrt_h2) * (J - I)

    # Draw ALL L_true causal SNPs together (no overlap)
    all_choices = rdm.choice(gamma_k, p, shape=(L_true,), replace=False)
    shared_choices = all_choices[0:n_shared]
    cts_snp_choices = all_choices[n_shared:]

    # --- Shared effects: MVN(0, S_G) across all k cell types ---
    B_shared = jnp.zeros((p, k))
    for i in range(n_shared):
        beta_k, shared_beta_key = rdm.split(beta_k)
        beta_i = rdm.multivariate_normal(shared_beta_key, jnp.zeros(k), S_G, shape=(1,))
        gamma_i = jnp.where(jnp.arange(p) == shared_choices[i], 1, 0).reshape(1, p)
        B_shared = B_shared + gamma_i.T @ beta_i

    # --- CTS effects: non-zero in exactly 1 cell type ---
    B_cts = jnp.zeros((p, k))
    cts_celltypes = jnp.array([], dtype=jnp.int32)

    if n_cts > 0:
        beta_k, ct_key = rdm.split(beta_k)
        cts_celltypes = rdm.choice(ct_key, k, shape=(n_cts,), replace=False)

        for i in range(n_cts):
            beta_k, eff_key = rdm.split(beta_k)
            snp_idx = cts_snp_choices[i]
            active_ct = cts_celltypes[i]
            sp_h2g_scalar = sp_h2g[active_ct]
            beta_val = jnp.sqrt(sp_h2g_scalar) * rdm.normal(eff_key)
            B_cts = B_cts.at[snp_idx, active_ct].set(beta_val)

    B = B_shared + B_cts
    G = X @ B

    s2g = jnp.std(G, axis=0)
    epsilon = jnp.finfo(jnp.float32).eps
    scale = jnp.sqrt(h2g) / (s2g + epsilon)

    # Residual covariance
    sqt_diff = jnp.sqrt(jnp.ones(k) - h2g)
    S_y = (sqt_diff ** 2) * I + rho_y * jnp.outer(sqt_diff, sqt_diff) * (J - I)

    resid = rdm.multivariate_normal(r_key, jnp.zeros(k), S_y, shape=(N,))
    Y = G * scale + resid

    return Y, shared_choices, cts_snp_choices, cts_celltypes, png_key


def main(args):
    argp = ap.ArgumentParser(
        description="Mixed-effects simulation with oracle L_infer = L_true"
    )
    argp.add_argument("IDX", type=str, help="Input file index")
    argp.add_argument("N", type=int, help="Sample size")
    argp.add_argument("n_shared", type=int, help="Number of shared effects (1 or 2)")
    argp.add_argument("n_cts", type=int, help="Number of CTS effects (0 or 3)")
    argp.add_argument("k", type=int, help="Number of cell types")
    argp.add_argument("rho_g", type=float, help="Genetic correlation")
    argp.add_argument("rho_y", type=float, help="Residual correlation")
    argp.add_argument("h2g_string", type=str, help="Heritability array '[x,x,...]'")
    argp.add_argument("seed", type=int, help="Random seed")
    argp.add_argument("Line", type=int, help="Parameter line index")
    argp.add_argument("sweep_tag", type=str, nargs="?", default="mixed_effects",
                       help="Tag for output filenames (default: mixed_effects)")

    args = argp.parse_args(args)

    IDX = args.IDX
    N = args.N
    n_shared = args.n_shared
    n_cts = args.n_cts
    k = args.k
    rho_g = args.rho_g
    rho_y = args.rho_y
    h2g_string = args.h2g_string.strip("[]")
    h2g_array = [float(num) for num in h2g_string.split(",")]
    h2g = jnp.array(h2g_array)
    h2g_string_f = h2g_string.replace(",", "_").replace(" ", "")
    seed = args.seed
    Line = args.Line
    sweep_tag = args.sweep_tag

    L_true = n_shared + n_cts
    L_infer = L_true  # oracle: infer with the correct L

    # Setup
    key = rdm.PRNGKey(seed)
    png_key, x_key = rdm.split(key)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")

    # Compute LD and simulate genotypes
    L_chol, LD, mu = hf._gen_ld(IDX)
    X = hf.sim_geno(L_chol, N, x_key)

    # Simulate phenotype once
    pheno, shared_choices, cts_snp_choices, cts_celltypes, png_key = sim_pheno(
        X, k, n_shared, n_cts, rho_g, rho_y, h2g, png_key
    )

    pheno_array = np.array(pheno)
    Y = pheno_array

    gene = IDX.split("/")[-1]

    # File prefix shared by all outputs for this replicate
    prefix = (
        f"{IDX}_{N}_{n_shared}_{n_cts}_{L_true}_{k}_"
        f"{rho_g}_{rho_y}_{h2g_string_f}_{seed}.{sweep_tag}"
    )

    # Save X/Y so the mvSuSiE R job can read them
    x_file = f"{prefix}.X.sim.tsv"
    y_file = f"{prefix}.Y.sim.tsv"
    if not os.path.exists(x_file):
        np.savetxt(x_file, X, delimiter="\t", fmt="%f")
    if not os.path.exists(y_file):
        np.savetxt(y_file, Y, delimiter="\t", fmt="%f")

    # =============================================================
    # scFM inference (oracle L + max_diag pruning @ 0.3)
    # =============================================================
    start_time = time.time()

    result_scfm = finemap(
        pheno, X, L_infer,
        prior_covar_filter=0.8,
        prior_covar_filter_mode="max_diag",
    )

    # Assemble the selector (first shared, then CTS) in a stable order
    selector = jnp.concatenate([shared_choices, cts_snp_choices])
    causal_types = ["shared"] * n_shared + ["CTS"] * n_cts

    pip_scfm = np.array(result_scfm.pip_all[selector])
    cs_size_scfm = (
        result_scfm.cs.groupby("CSIndex")["SNPIndex"].count().reset_index()
    )
    scfm_cs_snps = (
        jnp.array(pd.to_numeric(result_scfm.cs.SNPIndex))
        if not result_scfm.cs.empty
        else jnp.array([], dtype=jnp.int32)
    )
    accuracy_scfm = (
        float(jnp.sum(jnp.isin(selector, scfm_cs_snps))) / L_true
    )
    accuracy_scfm_shared = (
        float(jnp.sum(jnp.isin(selector[:n_shared], scfm_cs_snps))) / n_shared
        if n_shared > 0 else 0.0
    )
    accuracy_scfm_cts = (
        float(jnp.any(jnp.isin(selector[n_shared:], scfm_cs_snps)))
        if n_cts > 0 else 0.0
    )

    # =============================================================
    # Per-cell-type SuSiE (finemap on each column of Y)
    # =============================================================
    def split_matrix_into_columns(matrix):
        transposed = list(zip(*matrix))
        return [jnp.array(col)[:, jnp.newaxis] for col in transposed]

    Y_cols = split_matrix_into_columns(pheno)
    pip_result = []
    cs_result = []
    for Y_k in Y_cols:
        res = finemap(Y_k, X, L_infer)
        pip_result.append(res.pip_all)
        cs_result.append(res.cs)

    # Tag each cell type's CS with its cell-type index so we can count
    # how many cell types contribute a CS at each CSIndex.
    _cs_labeled = [
        cs.assign(cell_type=k_idx)
        for k_idx, cs in enumerate(cs_result)
        if not cs.empty
    ]
    if _cs_labeled:
        cs_all = pd.concat(_cs_labeled, axis=0, ignore_index=True)
    else:
        cs_all = pd.DataFrame(columns=["CSIndex", "SNPIndex", "cell_type"])

    cs_susie = cs_all.drop_duplicates(subset="SNPIndex")

    # SuSiE CS size per CSIndex = (union CS size) / (# cell types with a CS
    # at that CSIndex). Apple-to-apple with scFM/CAFEH/mvSuSiE, which emit
    # a single joint CS per effect; see final_sim_setting.md.
    if not cs_all.empty:
        _union_size = (
            cs_susie.groupby("CSIndex")["SNPIndex"].count().reset_index(name="union_size")
        )
        _n_ct_per_idx = (
            cs_all.drop_duplicates(subset=["CSIndex", "cell_type"])
            .groupby("CSIndex")
            .size()
            .reset_index(name="n_ct")
        )
        cs_size_susie = _union_size.merge(_n_ct_per_idx, on="CSIndex", how="left")
        cs_size_susie["SNPIndex"] = (
            cs_size_susie["union_size"] / cs_size_susie["n_ct"]
        )
        cs_size_susie = cs_size_susie[["CSIndex", "SNPIndex"]]
    else:
        cs_size_susie = pd.DataFrame({"CSIndex": [1], "SNPIndex": [0]})

    pip_matrix = jnp.column_stack(pip_result)
    susie_shared_pip = make_pip(pip_matrix.T)
    pip_susie = np.array(susie_shared_pip[selector])
    susie_cs_snps = (
        jnp.array(cs_susie.SNPIndex.values, dtype=jnp.int32)
        if not cs_susie.empty
        else jnp.array([], dtype=jnp.int32)
    )
    accuracy_susie = (
        float(jnp.sum(jnp.isin(selector, susie_cs_snps))) / L_true
    )
    accuracy_susie_shared = (
        float(jnp.sum(jnp.isin(selector[:n_shared], susie_cs_snps))) / n_shared
        if n_shared > 0 else 0.0
    )
    accuracy_susie_cts = (
        float(jnp.any(jnp.isin(selector[n_shared:], susie_cs_snps)))
        if n_cts > 0 else 0.0
    )

    # =============================================================
    # CAFEH
    # =============================================================
    X_np = np.array(X)
    cafeh_X = X_np.T
    cafeh_Y = pheno_array.T
    cafeh = fit_cafeh_genotype(cafeh_X, cafeh_Y, K=L_infer)

    credible_sets = cafeh.get_credible_sets(0.90)

    indices = []
    values = []
    for key_i, items in credible_sets.items():
        for item in items:
            indices.append(key_i)
            values.append(item)
    credible_sets_df = pd.DataFrame({"Index": indices, "Values": values})
    variant_report = summary_table(
        cafeh, filter_variants=False, max_snps=500, min_p_active=0.5
    )

    def make_shared_pip_cafeh(selectors):
        res = []
        for variant in selectors:
            pip_v = variant_report.loc[
                variant_report["variant_id"] == variant, "pip"
            ].to_numpy()
            shared_pip = 1 - jnp.prod(1 - pip_v)
            res.append(float(shared_pip))
        return res

    pip_cafeh = np.array(make_shared_pip_cafeh(selector))

    cs_size_cafeh = (
        credible_sets_df.rename(columns={"Index": "CSIndex", "Values": "SNPIndex"})
        .groupby("CSIndex")["SNPIndex"]
        .count()
        .reset_index()
    )
    cafeh_purity = cafeh.get_purity(0.9)
    cs_size_cafeh["purity"] = cafeh_purity
    cs_size_cafeh = cs_size_cafeh[cs_size_cafeh.purity > 0.5].drop(columns="purity")
    cs_size_cafeh["CSIndex"] += 1

    filtered_cs_cafeh = credible_sets_df[
        credible_sets_df.Index.isin(cs_size_cafeh.CSIndex.values - 1)
    ]
    cafeh_cs_snps = (
        jnp.array(pd.to_numeric(filtered_cs_cafeh.Values), dtype=jnp.int32)
        if not filtered_cs_cafeh.empty
        else jnp.array([], dtype=jnp.int32)
    )
    accuracy_cafeh = (
        float(jnp.sum(jnp.isin(selector, cafeh_cs_snps))) / L_true
    )
    accuracy_cafeh_shared = (
        float(jnp.sum(jnp.isin(selector[:n_shared], cafeh_cs_snps))) / n_shared
        if n_shared > 0 else 0.0
    )
    accuracy_cafeh_cts = (
        float(jnp.any(jnp.isin(selector[n_shared:], cafeh_cs_snps)))
        if n_cts > 0 else 0.0
    )

    end_time = time.time()
    execution_time = end_time - start_time

    # =============================================================
    # FDP computation (CS-wise false discovery proportion)
    # =============================================================
    selector_set = set(int(s) for s in selector)

    # scFM FDP
    scfm_cs_indices = result_scfm.cs["CSIndex"].unique() if not result_scfm.cs.empty else []
    n_cs_scfm = len(scfm_cs_indices)
    n_cs_true_scfm = 0
    for cs_idx in scfm_cs_indices:
        cs_snps = set(int(x) for x in result_scfm.cs[result_scfm.cs["CSIndex"] == cs_idx]["SNPIndex"])
        if cs_snps & selector_set:
            n_cs_true_scfm += 1
    fdp_scfm = (n_cs_scfm - n_cs_true_scfm) / n_cs_scfm if n_cs_scfm > 0 else 0.0

    # SuSiE FDP (across all per-cell-type CSs)
    n_cs_susie = 0
    n_cs_true_susie = 0
    for cs_k in cs_result:
        if not cs_k.empty:
            for cs_idx in cs_k["CSIndex"].unique():
                cs_snps = set(int(x) for x in cs_k[cs_k["CSIndex"] == cs_idx]["SNPIndex"])
                if len(cs_snps) > 0:
                    n_cs_susie += 1
                    if cs_snps & selector_set:
                        n_cs_true_susie += 1
    fdp_susie = (n_cs_susie - n_cs_true_susie) / n_cs_susie if n_cs_susie > 0 else 0.0

    # CAFEH FDP (only CSs with purity > 0.5)
    n_cs_cafeh = len(cs_size_cafeh)
    n_cs_true_cafeh = 0
    for _, row in cs_size_cafeh.iterrows():
        cs_idx_0based = int(row["CSIndex"]) - 1
        cs_snps = set(int(x) for x in credible_sets_df[credible_sets_df.Index == cs_idx_0based]["Values"])
        if cs_snps & selector_set:
            n_cs_true_cafeh += 1
    fdp_cafeh = (n_cs_cafeh - n_cs_true_cafeh) / n_cs_cafeh if n_cs_cafeh > 0 else 0.0

    # =============================================================
    # Assemble output dataframes
    # =============================================================

    # --- PIP: one row per causal SNP, tagged by causal_type ---
    pip_rows = []
    for l_idx in range(L_true):
        pip_rows.append(
            {
                "Gene": gene,
                "locus": Line,
                "N": N,
                "n_shared": n_shared,
                "n_cts": n_cts,
                "L_true": L_true,
                "k": k,
                "rho_g": rho_g,
                "rho_y": rho_y,
                "h2g": str(h2g_array),
                "seed": seed,
                "SNP_index": int(selector[l_idx]),
                "causal_type": causal_types[l_idx],
                "scfm": float(pip_scfm[l_idx]),
                "susie": float(pip_susie[l_idx]),
                "cafeh": float(pip_cafeh[l_idx]),
            }
        )
    df_pip = pd.DataFrame(pip_rows)

    # --- CS size: one row per CSIndex 1..L_infer, method-wise sizes ---
    cs_size_df = pd.DataFrame(data=jnp.arange(L_infer) + 1, columns=["CSIndex"])
    cs_size_df = (
        cs_size_df.merge(cs_size_scfm, how="left", on="CSIndex")
        .rename(columns={"SNPIndex": "scfm"})
        .merge(cs_size_susie[["CSIndex", "SNPIndex"]], how="left", on="CSIndex")
        .rename(columns={"SNPIndex": "susie"})
        .merge(cs_size_cafeh, how="left", on="CSIndex")
        .rename(columns={"SNPIndex": "cafeh"})
        .fillna(0)
    )

    meta_cols = {
        "Gene": gene,
        "locus": Line,
        "N": N,
        "n_shared": n_shared,
        "n_cts": n_cts,
        "L_true": L_true,
        "k": k,
        "rho_g": rho_g,
        "rho_y": rho_y,
        "h2g": str(h2g_array),
        "seed": seed,
    }
    for col, val in meta_cols.items():
        cs_size_df[col] = val

    # --- Accuracy (= calibration), per causal_type ---
    acc_rows = []
    for method_name, acc_s, acc_c in [
        ("scfm",  accuracy_scfm_shared,  accuracy_scfm_cts),
        ("susie", accuracy_susie_shared, accuracy_susie_cts),
        ("cafeh", accuracy_cafeh_shared, accuracy_cafeh_cts),
    ]:
        acc_rows.append({"Method": method_name, "causal_type": "shared",
                         "accuracy": acc_s, **meta_cols})
        acc_rows.append({"Method": method_name, "causal_type": "CTS",
                         "accuracy": acc_c, **meta_cols})

    acc_cols = [
        "Method", "Gene", "locus", "N", "n_shared", "n_cts", "L_true", "k",
        "rho_g", "rho_y", "h2g", "seed", "causal_type", "accuracy",
    ]
    df_acc = pd.DataFrame(acc_rows)[acc_cols]

    # --- FDP: one row per method ---
    fdp_rows = []
    for method_name, n_ret, n_true, fdp_val in [
        ("scfm",  n_cs_scfm,  n_cs_true_scfm,  fdp_scfm),
        ("susie", n_cs_susie, n_cs_true_susie, fdp_susie),
        ("cafeh", n_cs_cafeh, n_cs_true_cafeh, fdp_cafeh),
    ]:
        fdp_rows.append({
            "Method": method_name, **meta_cols,
            "n_cs_retained": n_ret, "n_cs_true": n_true, "fdp": fdp_val,
        })
    fdp_cols = [
        "Method", "Gene", "locus", "N", "n_shared", "n_cts", "L_true", "k",
        "rho_g", "rho_y", "h2g", "seed", "n_cs_retained", "n_cs_true", "fdp",
    ]
    df_fdp = pd.DataFrame(fdp_rows)[fdp_cols]

    # =============================================================
    # Write files
    # =============================================================
    df_pip.to_csv(f"{prefix}.pip.tsv", sep="\t", index=False)
    cs_size_df.to_csv(f"{prefix}.cs.size.tsv", sep="\t", index=False)
    df_acc.to_csv(f"{prefix}.acc.tsv", sep="\t", index=False)
    df_fdp.to_csv(f"{prefix}.fdp.tsv", sep="\t", index=False)

    with open(f"{prefix}.time.tsv", "w") as f:
        f.write("Execution Time (seconds)\n")
        f.write(f"{execution_time}\n")

    print(
        f"Done: {gene}, n_shared={n_shared}, n_cts={n_cts}, "
        f"L_infer={L_infer}, seed={seed}, time={execution_time:.1f}s"
    )

    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
