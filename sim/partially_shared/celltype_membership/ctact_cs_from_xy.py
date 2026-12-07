#! /usr/bin/env python
# Per-credible-set cell-type activity, Python leg, WITHOUT refitting scFM.
#
# Reads what the original cell-type-FDP campaign (sweep_tag 'ctfdr') already
# persisted for a prefix:
#   {prefix}.X.sim.tsv / {prefix}.Y.sim.tsv     -> refit SuSiE + CAFEH per CS
#   {prefix}.celltype_membership.tsv            -> scFM per-effect membership
#                                                  (has_cs, m_0..m_{k-1})
# and writes {prefix}.ct_activity_cs.tsv (long: method, cs_id, cell_type,
# active) for scfm / susie / cafeh. The scFM rows are exactly the effects that
# formed a CS in the original run (cs_id = effect index), so scFM is untouched;
# SuSiE and CAFEH are deterministic refits on the identical X/Y.
#
# Arguments mirror sim_pheno_celltype_membership.py so the SLURM driver is a
# drop-in (same prefix construction).

import argparse as ap
import sys

import numpy as np
import pandas as pd
import jax
import jax.numpy as jnp

from ctact_lib import (susie_cs_activity, cafeh_cs_activity, union_activity,
                       activity_rows, gene_rows, write_cs_table)

jax.config.update("jax_enable_x64", True)
jax.config.update("jax_default_matmul_precision", "highest")


def main(args):
    argp = ap.ArgumentParser(description="per-CS cell-type activity from persisted X/Y")
    argp.add_argument("IDX", type=str)
    argp.add_argument("N", type=int)
    argp.add_argument("L", type=int)
    argp.add_argument("k", type=int)
    argp.add_argument("c", type=int)
    argp.add_argument("rho_g", type=float)
    argp.add_argument("rho_y", type=float)
    argp.add_argument("h2g_string", type=str)
    argp.add_argument("seed", type=int)
    argp.add_argument("Line", type=int)
    argp.add_argument("sweep_tag", type=str)
    a = argp.parse_args(args)

    h2g_string = a.h2g_string.strip("[]")
    h2g_array = [float(num) for num in h2g_string.split(",")]
    h2g_string_f = h2g_string.replace(",", "_").replace(" ", "")
    k, L = a.k, a.L
    gene = a.IDX.split("/")[-1]
    prefix = (f"{a.IDX}_{a.N}_{L}_{k}_{a.c}_{a.rho_g}_{a.rho_y}_"
              f"{h2g_string_f}_{a.seed}.{a.sweep_tag}")

    X = jnp.array(np.loadtxt(f"{prefix}.X.sim.tsv", delimiter="\t"))
    Y = jnp.array(np.loadtxt(f"{prefix}.Y.sim.tsv", delimiter="\t"))
    assert Y.shape[1] == k, f"Y has {Y.shape[1]} columns, expected k={k}"

    meta = {
        "Gene": gene, "locus": gene, "N": a.N, "L": L, "k": k, "c": a.c,
        "rho_g": a.rho_g, "rho_y": a.rho_y, "h2g": str(h2g_array),
        "seed": a.seed, "Line": a.Line,
    }

    # scFM: per-effect membership from the original run (effects with a CS).
    mem = pd.read_csv(f"{prefix}.celltype_membership.tsv", sep="\t")
    scfm_cs = []
    for _, r in mem[mem["has_cs"] == 1].sort_values("effect").iterrows():
        vec = np.array([int(r[f"m_{i}"]) for i in range(k)], dtype=int)
        scfm_cs.append((str(int(r["effect"])), vec))

    susie_cs = susie_cs_activity(Y, X, L, k)
    cafeh_cs = cafeh_cs_activity(X, Y, L, k)

    rows = (activity_rows(meta, "scfm", scfm_cs, k)
            + activity_rows(meta, "susie", susie_cs, k)
            + activity_rows(meta, "cafeh", cafeh_cs, k))
    out = f"{prefix}.ct_activity_cs.tsv"
    write_cs_table(out, rows)
    print(f"Wrote {out}  n_cs scfm={len(scfm_cs)} susie={len(susie_cs)} "
          f"cafeh={len(cafeh_cs)}  k={k}")

    # Re-emit the gene-level union table from the SAME fits so per-gene power
    # and per-CS FDP come from one run (CAFEH/CASE fits are not bit-reproducible
    # across runs; scFM here is the original fit, so its union is unchanged).
    old = f"{prefix}.ct_activity.tsv"
    old_df = pd.read_csv(old, sep="\t")
    old_scfm = old_df[old_df["method"] == "scfm"].sort_values("cell_type")["active"].to_numpy()
    scfm_union = union_activity(scfm_cs, k)
    assert np.array_equal(old_scfm, scfm_union), "scFM union differs from original run"
    gene_tbl = (gene_rows(meta, "scfm", scfm_union, k)
                + gene_rows(meta, "susie", union_activity(susie_cs, k), k)
                + gene_rows(meta, "cafeh", union_activity(cafeh_cs, k), k))
    old_df.to_csv(f"{prefix}.ct_activity.pre20260923.tsv", sep="\t", index=False)
    pd.DataFrame(gene_tbl).to_csv(old, sep="\t", index=False)
    print(f"Re-emitted {old} (previous copy -> .ct_activity.pre20260923.tsv)")


if __name__ == "__main__":
    main(sys.argv[1:])
