"""Concatenate per-gene entropy TSVs into a master long-format TSV.

Schema (the kept_at_0.8 column is dropped on aggregation — retired):
  gene effect top_pip_snp top_pip H_tilde H_tilde_diag top_eigval
  rank1_ratio sign_consistency trace max_diag min_diag delta_logL
  k cell_type p_i

CS-pass filter for downstream Phase-3 work uses top_pip.notna()
(missing top_pip_snp values get serialized as the literal string "nan").

Output: <root>/output/all_effects_entropy.tsv
"""

import glob
import os
import pandas as pd

ROOT     = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/04_entropy"
# Per-gene entropy written by the scFM fit (run_scfm_unified.py), restricted to
# the scFM eGenes.
IN_DIR   = os.environ.get("ENTROPY_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/scfm")
EGENES   = os.environ.get("EGENES_SCFM", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/02_egenes/output/egenes_scfm.txt")
OUT_FILE = os.environ.get("OUT_FILE", f"{ROOT}/output/all_effects_entropy.tsv")


def main():
    with open(EGENES) as fh:
        egenes = [g.strip() for g in fh if g.strip()]
    files = [f"{IN_DIR}/{g}.entropy.tsv" for g in egenes]
    absent = [f for f in files if not os.path.exists(f)]
    if absent:
        raise SystemExit(f"{len(absent)} eGenes without an entropy file, e.g. {absent[0]}")
    print(f"Found {len(files)} per-gene files")

    dfs = []
    for i, f in enumerate(files, 1):
        if os.path.getsize(f) == 0:
            continue
        dfs.append(pd.read_csv(f, sep="\t"))
        if i % 500 == 0:
            print(f"  loaded {i}/{len(files)}")

    df = pd.concat(dfs, ignore_index=True)
    df = df.drop(columns=["kept_at_0.8"], errors="ignore")
    print(f"Concatenated: {len(df):,} rows total")

    ef_cols = [c for c in df.columns if c not in ("cell_type", "p_i")]
    per_effect = df.drop_duplicates(subset=["gene", "effect"])[ef_cols]

    n_effects_total = len(per_effect)
    n_genes_total   = per_effect["gene"].nunique()
    cs_pass         = per_effect["top_pip"].notna()
    n_effects_cspass = int(cs_pass.sum())
    n_genes_cspass   = per_effect.loc[cs_pass, "gene"].nunique()

    print()
    print("=== Per-effect summary ===")
    print(f"  total effects (10 per gene)        : {n_effects_total:,}")
    print(f"  genes total                        : {n_genes_total:,}")
    print(f"  CS-pass effects (top_pip.notna)    : {n_effects_cspass:,}")
    print(f"  genes with >=1 CS-pass effect      : {n_genes_cspass:,}")
    print()
    print("=== k distribution (CS-pass effects) ===")
    k_dist = per_effect.loc[cs_pass, "k"].value_counts().sort_index()
    print(k_dist.to_string())
    print()
    print("=== H_tilde quantiles (CS-pass effects) ===")
    print(per_effect.loc[cs_pass, "H_tilde"].describe().to_string())

    df.to_csv(OUT_FILE, sep="\t", index=False)
    print(f"\nWrote {OUT_FILE}")


if __name__ == "__main__":
    main()
