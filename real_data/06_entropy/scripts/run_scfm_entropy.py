"""scFM Phase-1 entropy extractor.

For one gene: run scFM finemap with the canonical v2 config, then for every
effect l in [0, L-1] extract the posterior prior covariance V_l, eigvec
squared loadings p_i, normalized entropies H_tilde (eigvec) and
H_tilde_diag (sanity), plus the top-PIP SNP from result.cs (when l has a
passing CS).

Output (long format): <out_dir>/<gene>.entropy.tsv with one row per
(gene, effect, cell_type) triple. Effect-level scalars are repeated across
the k rows that share an effect.

Schema:
  gene effect kept_at_0.8 top_pip_snp top_pip H_tilde H_tilde_diag
  top_eigval rank1_ratio sign_consistency trace max_diag min_diag
  delta_logL k cell_type p_i

cell_type comes from per-gene <gene>.cell_types.txt (variable size; not
every gene has all 9 OneK1K CTs). p_i is u_1[i]^2 (sum to 1 within
effect).

OPTIONAL SECOND OUTPUT (Stage 12, cross-cell-type sharing)
----------------------------------------------------------
If a third argv <covar_dir> is given, also write <covar_dir>/<gene>.covar.tsv
carrying the full V_l off-diagonals that the entropy TSV throws away. The
entropy TSV schema above is UNCHANGED and byte-identical either way --
Figure 5 panels A/B/C must not move.

Rationale: p_i = u_1[i]^2 discards both the sign and the magnitude of the
effect direction, and V_l is rank-1 per effect (median lambda_1/trace =
0.9995 over CS-pass effects), so a within-effect correlation is degenerate
(+/-1). The cross-cell-type correlation only exists as an ACROSS-gene
average of V_l = lambda_l u_l u_l^T. See docs/real_data_stage12_ct_sharing.md.

Schema (long; one row per gene x effect x ordered CT pair i <= j):
  gene effect k ct_i ct_j v_ij resid_ij bbar_i bbar_j
  top_pip_snp top_pip rank1_ratio trace
"""

import os
import sys
import numpy as np
import pandas as pd
import jax
import jax.numpy as jnp

sys.path.append("/project2/nmancuso_8/users/crui/scfm/src")
from scfm.infer import finemap, expected_loglikelihood

jax.config.update("jax_enable_x64", True)
jax.config.update("jax_default_matmul_precision", "highest")

ID      = sys.argv[1]
OUT_DIR = sys.argv[2]
# Optional Stage-12 sidecar output. Absent -> behave exactly as before.
COVAR_DIR = sys.argv[3] if len(sys.argv) > 3 else None

# Per-gene input tree: corrected expression residuals (docs/real_data_resid_fix_rerun.md)
INPUT_ROOT = os.environ.get(
    "SCFM_INPUT_ROOT",
    "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/00_preprocessing/output/inputs_corrected")
if "_archive" in INPUT_ROOT:
    sys.exit("archive path given")
DATADIR = f"{INPUT_ROOT}/{ID}"
geno_f  = f"{DATADIR}/{ID}.geno.resid.tsv"
pheno_f = f"{DATADIR}/{ID}.pheno.resid.m.tsv"
bim_f   = f"{DATADIR}/{ID}.bim"
ct_f    = f"{DATADIR}/{ID}.cell_types.txt"

# Load data
X = jnp.array(pd.read_csv(geno_f,  sep="\t", header=None).to_numpy())
Y = jnp.array(pd.read_csv(pheno_f, sep="\t", header=None).to_numpy())
cell_types = open(ct_f).read().split()
snpids = [parts[1] for parts in
          (line.rstrip("\n").split("\t") for line in open(bim_f))
          if len(parts) >= 2]

L = 10
n, p = X.shape
k = Y.shape[1]
assert len(cell_types) == k, f"{ID}: cell_types ({len(cell_types)}) != k ({k})"

print(f"Gene {ID}: n={n} p={p} k={k} CTs={cell_types}")

# Run scFM WITHOUT prior_covar_filter so each effect retains its own V_l.
# The filter is re-derived post-hoc as kept_at_0.8 below — same logic as
# legacy extract_prior_covar_for_gene.py. With prior_covar_filter=0.8,
# scFM overwrites filtered-out V_l with a placeholder so we can't compute
# meaningful entropy on the dropped effects. check_null_threshold=0
# matches Stage 01.
result = finemap(Y, X, L=L,
                 prior_covar_filter=None,
                 check_null_threshold=0)

# Per-effect log-likelihood gain
logL_full = float(expected_loglikelihood(Y, X, result.post, result.prior))
delta_logL = []
for l in range(L):
    post_zero_l = result.post._replace(prob=result.post.prob.at[l, :].set(0.0))
    delta_logL.append(logL_full - float(expected_loglikelihood(Y, X, post_zero_l, result.prior)))

# kept_at_0.8: scFM keep rule using max_diag log10 ratio <= 0.8
max_diag_vals = np.array([np.max(np.diag(np.array(result.prior.var_b[l]))) for l in range(L)])
ref = float(max_diag_vals[0])
kept_threshold = ref * (10 ** (-0.8))
kept_mask = max_diag_vals >= kept_threshold

# Per-effect top-PIP SNP from result.cs (when CS exists for this l).
# result.cs columns: SNPIndex, alpha, c_alpha, CSIndex (1-based)
top_snp_by_effect = {}
top_pip_by_effect = {}
if result.cs is not None and len(result.cs) > 0:
    cs = result.cs.copy()
    # within each CS, take row of max alpha
    leads = cs.loc[cs.groupby("CSIndex")["alpha"].idxmax()]
    for _, r in leads.iterrows():
        l_idx = int(r["CSIndex"]) - 1   # back to 0-indexed effect
        si = int(r["SNPIndex"])
        if 0 <= si < len(snpids):
            top_snp_by_effect[l_idx] = snpids[si]
        else:
            top_snp_by_effect[l_idx] = ""
        top_pip_by_effect[l_idx] = float(r["alpha"])


def shannon_norm(p_vec):
    """Normalized Shannon entropy on a probability vector (returns NaN if k<=1)."""
    p_vec = np.asarray(p_vec, dtype=float)
    if p_vec.size <= 1:
        return float("nan")
    p_safe = p_vec[p_vec > 0]
    H = -np.sum(p_safe * np.log(p_safe))
    return float(H / np.log(p_vec.size))


rows = []
covar_rows = []

# Cross-CT residual covariance: one k x k per gene (not per effect).
resid_var = np.array(result.prior.resid_var)

for l in range(L):
    cov = np.array(result.prior.var_b[l])
    diag = np.diag(cov).astype(float)

    # Eigendecomposition
    eigvals, eigvecs = np.linalg.eigh(cov)
    # eigh returns ascending — top is the last column
    top_eigval = float(eigvals[-1])
    trace = float(np.sum(np.abs(eigvals)))
    rank1_ratio = top_eigval / trace if trace > 0 else 0.0
    u1 = eigvecs[:, -1]

    # Squared loadings
    p_loadings = u1 ** 2
    p_loadings_sum = float(p_loadings.sum())
    if p_loadings_sum > 0:
        p_loadings = p_loadings / p_loadings_sum

    H_tilde = shannon_norm(p_loadings)

    # Diagonal-normalized entropy (sanity)
    diag_pos = np.clip(diag, 0, None)
    diag_sum = float(diag_pos.sum())
    p_diag = diag_pos / diag_sum if diag_sum > 0 else np.zeros_like(diag_pos)
    H_tilde_diag = shannon_norm(p_diag) if diag_sum > 0 else float("nan")

    # Sign consistency on u1
    pos = int(np.sum(u1 > 0))
    neg = int(np.sum(u1 < 0))
    sign_consistency = max(pos, neg) / k

    top_pip_snp = top_snp_by_effect.get(l, "")
    top_pip     = top_pip_by_effect.get(l, float("nan"))

    if COVAR_DIR is not None:
        # PIP-weighted posterior mean effect per CT: bbar = sum_j alpha_lj mu_lj
        bbar = np.einsum("p,pk->k",
                         np.array(result.post.prob[l]),
                         np.array(result.post.mean_b[l]))
        for i in range(k):
            for j in range(i, k):
                covar_rows.append({
                    "gene":        ID,
                    "effect":      l + 1,
                    "k":           k,
                    "ct_i":        cell_types[i],
                    "ct_j":        cell_types[j],
                    "v_ij":        float(cov[i, j]),
                    "resid_ij":    float(resid_var[i, j]),
                    "bbar_i":      float(bbar[i]),
                    "bbar_j":      float(bbar[j]),
                    "top_pip_snp": top_pip_snp,
                    "top_pip":     top_pip,
                    "rank1_ratio": rank1_ratio,
                    "trace":       trace,
                })

    for i, ct in enumerate(cell_types):
        rows.append({
            "gene":             ID,
            "effect":           l + 1,
            "kept_at_0.8":      bool(kept_mask[l]),
            "top_pip_snp":      top_pip_snp,
            "top_pip":          top_pip,
            "H_tilde":          H_tilde,
            "H_tilde_diag":     H_tilde_diag,
            "top_eigval":       top_eigval,
            "rank1_ratio":      rank1_ratio,
            "sign_consistency": sign_consistency,
            "trace":            trace,
            "max_diag":         float(np.max(diag)),
            "min_diag":         float(np.min(diag)),
            "delta_logL":       delta_logL[l],
            "k":                k,
            "cell_type":        ct,
            "p_i":              float(p_loadings[i]),
        })

os.makedirs(OUT_DIR, exist_ok=True)
out_path = f"{OUT_DIR}/{ID}.entropy.tsv"
df = pd.DataFrame(rows)
df.to_csv(out_path, sep="\t", index=False)
print(f"Wrote {out_path}  rows={len(df)}  effects={L}  kept_at_0.8={int(kept_mask.sum())}")

if COVAR_DIR is not None:
    os.makedirs(COVAR_DIR, exist_ok=True)
    covar_path = f"{COVAR_DIR}/{ID}.covar.tsv"
    cdf = pd.DataFrame(covar_rows)
    cdf.to_csv(covar_path, sep="\t", index=False)
    print(f"Wrote {covar_path}  rows={len(cdf)}  pairs_per_effect={k*(k+1)//2}")
