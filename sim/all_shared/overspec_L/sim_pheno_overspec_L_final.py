#! /usr/bin/env python

# L-overspecification simulation (all-shared generative model).
#
# Forked from sim/sim_pheno_sweep_shared.py. The ONE structural difference:
# the oracle-L rule (L_INFER = L_true, MASTER.md §2) is deliberately broken.
# The generative model is held fixed at L_sim causal effects while every
# method is fit with L_infer effects, sweeping L_infer over {2, 3, 5, 10}.
#
# Consequences of the split, all handled below:
#   - sim_pheno() draws L_sim causal SNPs (the truth never changes).
#   - finemap / mvSuSiE / CAFEH / per-CT SuSiE are all fit at L_infer.
#   - Coverage denominators are L_sim (there are only ever L_sim true
#     effects to find), NOT L_infer.
#   - The CS-size frame spans 1..L_infer, since a method may return up to
#     L_infer credible sets. Empty slots are 0-filled and dropped at plot
#     time by the shared `filter(value > 0)`.
#   - PIP rows are one per true causal SNP, so L_sim rows.
#
# Seeding is LINE-INDEPENDENT by design (see run_overspec_L_final.sh): all
# four L_infer arms of a gene share one simulated dataset, so the arms are a
# paired comparison in which only L_infer varies. The X/Y matrices therefore
# use a `data_prefix` that omits L_infer -- one 19 MB pair per gene, rewritten
# identically by each arm, instead of four copies.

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


def one_hot(idx, p):
    return jnp.where(jnp.arange(p) == idx, 1, 0)


def make_pip(alpha):
    pip = -jnp.expm1(jnp.sum(jnp.log1p(-alpha), axis=0))
    return pip


vmap_one_hot = jax.vmap(one_hot, (0, None))


def sim_pheno(X: ArrayLike, L: int, k: int, c: int, rho_g: float, rho_y: float, h2g: ArrayLike, png_key):
    # c is the number of cell types that have shared causal effects.
    # L here is always L_sim -- the truth is independent of what we fit.
    png_key, gamma_k, beta_k, r_key = rdm.split(png_key, num=4)

    N, p = X.shape
    I = jnp.eye(c)
    J = jnp.ones((c, c))
    sp_h2g = h2g[:c] / L
    sqrt_h2 = jnp.sqrt(sp_h2g)
    S_G = sp_h2g * I + rho_g * jnp.outer(sqrt_h2, sqrt_h2) * (J - I)

    # sample causal snps
    vmap_one_hot_local = jax.vmap(one_hot, (0, None))
    choices = rdm.choice(gamma_k, p, shape=(L,), replace=False)
    gamma = vmap_one_hot_local(choices, p)

    # sample causal effects
    beta_c = rdm.multivariate_normal(beta_k, jnp.zeros(c), S_G, shape=(L,))
    beta_nc = jnp.zeros((L, k - c))
    beta = jnp.concatenate([beta_c, beta_nc], axis=1)

    # generates p x k causal effect matrix
    B = gamma.T @ beta
    G = X @ B

    s2g = jnp.std(G, axis=0)
    epsilon = jnp.finfo(jnp.float32).eps
    scale = jnp.sqrt(h2g) / (s2g + epsilon)

    # Construct S_y
    Iy = jnp.eye(k)
    Jy = jnp.ones((k, k))
    sqt_diff = jnp.sqrt(jnp.ones(k) - h2g)
    S_y = (sqt_diff ** 2) * Iy + (rho_y) * jnp.outer(sqt_diff, sqt_diff) * (Jy - Iy)

    # sim resid
    resid = rdm.multivariate_normal(r_key, jnp.zeros(k), S_y, shape=(N,))

    Y = G * scale + resid

    return Y, choices, png_key


def main(args):
    argp = ap.ArgumentParser(description="L-overspecification simulation (all-shared)")
    argp.add_argument("IDX", type=str, help="Input file index")
    argp.add_argument("N", type=int, help="Sample size")
    argp.add_argument("L_sim", type=int, help="Number of TRUE shared effects (generative)")
    argp.add_argument("L_infer", type=int, help="Number of effects each method is FIT with")
    argp.add_argument("k", type=int, help="Number of cell types")
    argp.add_argument("c", type=int, help="Number of cell types with shared causal effects")
    argp.add_argument("rho_g", type=float, help="Genetic correlation")
    argp.add_argument("rho_y", type=float, help="Residual correlation")
    argp.add_argument("h2g_string", type=str, help="Heritability array '[x,x,...]'")
    argp.add_argument("seed", type=int, help="Random seed")
    argp.add_argument("Line", type=int, help="Parameter line index")
    argp.add_argument("sweep_tag", type=str, help="Sweep identifier (overspec_L_final)")
    argp.add_argument("--pcf", type=float, default=None,
                       help="Prior covariance filter threshold (max_diag mode). Default: None (no filter)")

    args = argp.parse_args(args)

    IDX = args.IDX
    N = args.N
    L_sim = args.L_sim
    L_infer = args.L_infer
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
    pcf = args.pcf

    gene = IDX.split("/")[-1]

    # Setup
    key = rdm.PRNGKey(seed)
    png_key, x_key = rdm.split(key)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")

    # Compute LD and simulate genotypes
    L_chol, LD, mu = hf._gen_ld(IDX)
    X = hf.sim_geno(L_chol, N, x_key)

    # Simulate phenotype -- L_sim causal effects, never L_infer
    pheno, selector, png_key = sim_pheno(X, L_sim, k, c, rho_g, rho_y, h2g, png_key)
    pheno_array = np.array(pheno)
    Y = pheno_array

    # File prefixes.
    #   data_prefix -- X/Y matrices. Omits L_infer: the seed is LINE-independent
    #                  so all arms of a gene generate byte-identical X/Y, and we
    #                  keep exactly one copy on disk (rewritten per arm).
    #   prefix      -- per-arm metric files, carries Li<L_infer>.
    stem = f"{IDX}_{N}_{L_sim}"
    tail = f"{k}_{c}_{rho_g}_{rho_y}_{h2g_string_f}_{seed}"
    data_prefix = f"{stem}_{tail}.{sweep_tag}"
    prefix = f"{stem}_Li{L_infer}_{tail}.{sweep_tag}"

    # Save X and Y for mvSuSiE / CASE (shared across the four L_infer arms)
    np.savetxt(f"{data_prefix}.X.sim.tsv", X, delimiter='\t', fmt='%f')
    np.savetxt(f"{data_prefix}.Y.sim.tsv", Y, delimiter='\t', fmt='%f')

    # =============================================================
    # scFM inference -- fit at L_infer
    # =============================================================
    start_time = time.time()

    if pcf is not None:
        result_scfm = finemap(pheno, X, L_infer,
                              prior_covar_filter=pcf,
                              prior_covar_filter_mode="max_diag")
    else:
        result_scfm = finemap(pheno, X, L_infer)

    end_time = time.time()
    execution_time = end_time - start_time

    # SCFM pip result
    pip_scfm = np.array(result_scfm.pip_all[selector])
    # SCFM credible set size
    cs_size_scfm = result_scfm.cs.groupby("CSIndex")["SNPIndex"].count().reset_index()
    # SCFM coverage -- denominator is L_sim, the number of effects that exist
    scfm_cs_snps = (
        jnp.array(pd.to_numeric(result_scfm.cs.SNPIndex))
        if not result_scfm.cs.empty
        else jnp.array([], dtype=jnp.int32)
    )
    accuracy_scfm = float(jnp.sum(jnp.isin(selector, scfm_cs_snps))) / L_sim

    # =============================================================
    # Per-cell-type SuSiE (finemap on each column of Y) -- fit at L_infer
    # =============================================================
    def split_matrix_into_columns(matrix):
        transposed = list(zip(*matrix))
        return [jnp.array(column)[:, jnp.newaxis] for column in transposed]

    result_matrices = split_matrix_into_columns(pheno)
    pip_result = []
    cs_result = []

    for index, Y_k in enumerate(result_matrices):
        result = finemap(Y_k, X, L_infer)
        pip_result.append(result.pip_all)
        cs_result.append(result.cs)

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
    # a single joint CS per effect; see MASTER.md §9.4.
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
        cs_size_susie = pd.DataFrame({'CSIndex': [1], 'SNPIndex': [0]})

    pip_matrix = jnp.column_stack(pip_result)
    result_susie = make_pip(pip_matrix.T)

    # SuSiE pip result
    pip_susie = np.array(result_susie[selector])
    # SuSiE coverage
    susie_cs_snps = (
        jnp.array(cs_susie.SNPIndex.values, dtype=jnp.int32)
        if not cs_susie.empty
        else jnp.array([], dtype=jnp.int32)
    )
    accuracy_susie = float(jnp.sum(jnp.isin(selector, susie_cs_snps))) / L_sim

    # =============================================================
    # CAFEH -- fit at K = L_infer
    # =============================================================
    X_np = np.array(X)
    cafeh_X = X_np.T
    cafeh_Y = pheno_array.T

    cafeh = fit_cafeh_genotype(cafeh_X, cafeh_Y, K=L_infer)

    # get 90% credible set
    credible_sets = cafeh.get_credible_sets(0.90)

    indices = []
    values = []
    for key_i, items in credible_sets.items():
        for item in items:
            indices.append(key_i)
            values.append(item)

    credible_sets_df = pd.DataFrame({"Index": indices, "Values": values})
    variant_report = summary_table(cafeh, filter_variants=False, max_snps=500, min_p_active=0.5)

    # CAFEH pip result
    def make_shared_pip_cafeh(selectors):
        res = []
        for variant in selectors:
            pip_v = variant_report.loc[variant_report["variant_id"] == variant, "pip"].to_numpy()
            shared_pip = 1 - jnp.prod(1 - pip_v)
            res.append(float(shared_pip))
        return res

    pip_cafeh = np.array(make_shared_pip_cafeh(selector))

    # CAFEH cs size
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

    # CAFEH coverage
    filtered_cs_cafeh = credible_sets_df[
        credible_sets_df.Index.isin(cs_size_cafeh.CSIndex.values - 1)
    ]
    cafeh_cs_snps = (
        jnp.array(pd.to_numeric(filtered_cs_cafeh.Values), dtype=jnp.int32)
        if not filtered_cs_cafeh.empty
        else jnp.array([], dtype=jnp.int32)
    )
    accuracy_cafeh = float(jnp.sum(jnp.isin(selector, cafeh_cs_snps))) / L_sim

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
    meta_cols = {
        "Gene": gene,
        "locus": Line,
        "N": N,
        "L_sim": L_sim,
        "L_infer": L_infer,
        "k": k,
        "c": c,
        "rho_g": rho_g,
        "rho_y": rho_y,
        "h2g": str(h2g_array),
        "seed": seed,
    }
    meta_names = list(meta_cols.keys())

    # --- PIP: one row per TRUE causal SNP (L_sim rows) ---
    pip_rows = []
    for l_idx in range(L_sim):
        pip_rows.append({
            **meta_cols,
            "SNP_index": int(selector[l_idx]),
            "scfm": float(pip_scfm[l_idx]),
            "susie": float(pip_susie[l_idx]),
            "cafeh": float(pip_cafeh[l_idx]),
        })
    pip_cols = meta_names + ["SNP_index", "scfm", "susie", "cafeh"]
    df_pip = pd.DataFrame(pip_rows)[pip_cols]

    # --- CS size: one row per CSIndex 1..L_infer (a method may return that many) ---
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
    for col, val in meta_cols.items():
        cs_size_df[col] = val

    # --- Coverage ---
    acc_rows = []
    for method_name, acc_val in [
        ("scfm", accuracy_scfm),
        ("susie", accuracy_susie),
        ("cafeh", accuracy_cafeh),
    ]:
        acc_rows.append({"Method": method_name, **meta_cols, "accuracy": acc_val})
    acc_cols = ["Method"] + meta_names + ["accuracy"]
    df_acc = pd.DataFrame(acc_rows)[acc_cols]

    # --- FDP: one row per method ---
    fdp_rows = []
    for method_name, n_ret, n_true, fdp_val in [
        ("scfm", n_cs_scfm, n_cs_true_scfm, fdp_scfm),
        ("susie", n_cs_susie, n_cs_true_susie, fdp_susie),
        ("cafeh", n_cs_cafeh, n_cs_true_cafeh, fdp_cafeh),
    ]:
        fdp_rows.append({
            "Method": method_name, **meta_cols,
            "n_cs_retained": n_ret, "n_cs_true": n_true, "fdp": fdp_val,
        })
    fdp_cols = ["Method"] + meta_names + ["n_cs_retained", "n_cs_true", "fdp"]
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
        f"Done: {gene}, {sweep_tag}, N={N}, L_sim={L_sim}, L_infer={L_infer}, "
        f"k={k}, c={c}, rho_g={rho_g}, rho_y={rho_y}, seed={seed}, "
        f"time={execution_time:.1f}s"
    )

    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
