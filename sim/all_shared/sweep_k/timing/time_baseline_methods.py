#!/usr/bin/env python
# Time scFM, SuSiE (per-CT), and CAFEH per (gene, k) on the PERSISTED
# X.sim/Y.sim from the sweep_k_final run -- no re-simulation. Call patterns
# mirror sim_pheno_sweep_shared.py exactly (incl. scFM's --pcf 0.8). Times the
# method CALL only (excludes process/library startup), to match how CASE's
# logged time is measured (CASE() compute only). mvSuSiE: time_mvsusie.r.
# CASE: parsed from its own SLURM logs (extract_case_timing.sh).
import sys, os, glob, time, warnings
import numpy as np
import jax
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)
jax.config.update("jax_default_matmul_precision", "highest")

from cafeh.cafeh_genotype import fit_cafeh_genotype
from scfm.infer import finemap

gene_dir = sys.argv[1]
gene     = sys.argv[2]
out_file = sys.argv[3]


def sync(x):
    # Force JAX async dispatch to complete so timing is real.
    return float(np.asarray(x).sum())


xfiles = sorted(glob.glob(os.path.join(gene_dir, f"{gene}_*.sweep_k_final.X.sim.tsv")))
rows = []
for xf in xfiles:
    base = os.path.basename(xf)[: -len(".X.sim.tsv")]          # ..._<seed>.sweep_k_final
    toks = base.split(".")[0].split("_")                       # gene_N_L_k_c_...
    N, L, k = int(toks[1]), int(toks[2]), int(toks[3])
    yf = xf[: -len(".X.sim.tsv")] + ".Y.sim.tsv"

    X = jnp.array(np.loadtxt(xf, delimiter="\t"))
    Y = jnp.array(np.loadtxt(yf, delimiter="\t"))
    if Y.ndim == 1:
        Y = Y[:, None]

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")

        # scFM -- joint multi-trait, pcf=0.8 (production setting)
        t0 = time.time()
        r = finemap(Y, X, L, prior_covar_filter=0.8, prior_covar_filter_mode="max_diag")
        sync(r.pip_all)
        t_scfm = time.time() - t0

        # SuSiE -- one independent fit per cell type (summed over the k CTs)
        t0 = time.time()
        for c in range(Y.shape[1]):
            r = finemap(Y[:, c:c + 1], X, L)
            sync(r.pip_all)
        t_susie = time.time() - t0

        # CAFEH -- joint colocalisation + 90% CS extraction
        t0 = time.time()
        caf = fit_cafeh_genotype(np.asarray(X).T, np.asarray(Y).T, K=L)
        caf.get_credible_sets(0.90)
        t_cafeh = time.time() - t0

    rows.append((gene, k, N, L, "scfm",  t_scfm))
    rows.append((gene, k, N, L, "susie", t_susie))
    rows.append((gene, k, N, L, "cafeh", t_cafeh))
    print(f"{gene} k={k}: scfm={t_scfm:.1f}s susie={t_susie:.1f}s cafeh={t_cafeh:.1f}s", flush=True)

with open(out_file, "w") as fh:
    fh.write("gene\tk\tN\tL\tmethod\ttime_sec\n")
    for r in rows:
        fh.write("\t".join(str(x) for x in r) + "\n")
print(f"wrote {out_file}", flush=True)
