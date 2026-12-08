#! /usr/bin/env python
"""
Stage 3 — aggregate per-SNP PIP files across all 200 canonical-baseline
genes into a single long-format TSV for downstream calibration binning
(see MASTER.md §9.9).
"""

import argparse as ap
import os
import sys
from pathlib import Path

import pandas as pd


METHOD_COLS = ["scfm", "susie", "cafeh", "mv_susie", "case", "case_strict"]


def main(args):
    argp = ap.ArgumentParser(description="Aggregate canonical-baseline per-SNP PIPs")
    argp.add_argument("--gene-tsv", required=True,
                      help="Path to 200_genes_sampled.tsv (one gene per line; first column = gene ID)")
    argp.add_argument("--data-root", required=True,
                      help="Sim data root containing per-gene subdirs (e.g. .../sim_data/200G)")
    argp.add_argument("--sweep-tag", default="calibration_baseline",
                      help="Sweep tag suffix (matches the *.<tag>.pip_all.whole.tsv pattern)")
    argp.add_argument("--out", required=True,
                      help="Output long-format TSV path")
    args = argp.parse_args(args)

    gene_tsv = Path(args.gene_tsv)
    data_root = Path(args.data_root)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    genes = []
    with open(gene_tsv) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if parts and parts[0]:
                genes.append(parts[0])

    long_frames = []
    missing = []
    missing_case = []
    n_case_na = 0
    for gene_id in genes:
        gene_dir = data_root / gene_id
        if not gene_dir.is_dir():
            missing.append(gene_id)
            continue
        matches = sorted(gene_dir.glob(f"*.{args.sweep_tag}.pip_all.whole.tsv"))
        if not matches:
            missing.append(gene_id)
            continue
        for fp in matches:
            df = pd.read_csv(fp, sep="\t")

            # Stage 2b (CASE) writes a separate slim file rather than appending a
            # column, so that it can run concurrently with the mvSuSiE Stage 2.
            # Join it here on the 0-based SNP_index.
            case_fp = Path(str(fp).replace(f".{args.sweep_tag}.pip_all.whole.tsv",
                                           f".{args.sweep_tag}.case.pip_all.tsv"))
            if case_fp.is_file():
                case_df = pd.read_csv(case_fp, sep="\t")[["SNP_index", "case"]]
                df = df.merge(case_df, on="SNP_index", how="left")
            else:
                missing_case.append(gene_id)
                df["case"] = pd.NA

            # Stage 2b-strict (CASE with a stricter prior-training screen, §9.9
            # "CASE strict sensitivity") writes the same slim layout under a
            # `.case_strict.` suffix with column `case`. Optional: genes without
            # it simply contribute no `case_strict` rows.
            strict_fp = Path(str(fp).replace(f".{args.sweep_tag}.pip_all.whole.tsv",
                                             f".{args.sweep_tag}.case_strict.pip_all.tsv"))
            if strict_fp.is_file():
                strict_df = (pd.read_csv(strict_fp, sep="\t")[["SNP_index", "case"]]
                             .rename(columns={"case": "case_strict"}))
                df = df.merge(strict_df, on="SNP_index", how="left")
            else:
                df["case_strict"] = pd.NA

            method_cols = [c for c in METHOD_COLS if c in df.columns]
            id_cols = [c for c in df.columns if c not in METHOD_COLS]
            long = df.melt(id_vars=id_cols, value_vars=method_cols,
                           var_name="method", value_name="pip")

            # Drop only the rows whose PIP is missing (i.e. CASE gaps); every
            # other method keeps its full complement of SNPs.
            n_before = len(long)
            long = long.dropna(subset=["pip"])
            n_case_na += n_before - len(long)

            long_frames.append(long)

    if not long_frames:
        sys.exit(f"ERROR: no pip_all.whole.tsv files found under {data_root}")

    out_df = pd.concat(long_frames, axis=0, ignore_index=True)
    out_df.to_csv(out_path, sep="\t", index=False)

    per_method = out_df["method"].value_counts()
    print(f"Aggregator: {len(genes) - len(missing)}/{len(genes)} genes loaded, "
          f"{len(out_df):,} rows across {per_method.size} methods")
    for m in METHOD_COLS:
        if m in per_method.index:
            print(f"    {m:<9} {per_method[m]:>12,} SNPs")
    if missing:
        print(f"  missing pip_all.whole.tsv for {len(missing)} genes: "
              f"{missing[:5]}{' ...' if len(missing) > 5 else ''}", file=sys.stderr)
    if missing_case:
        print(f"  missing case.pip_all.tsv for {len(missing_case)} genes: "
              f"{missing_case[:5]}{' ...' if len(missing_case) > 5 else ''}", file=sys.stderr)
    if n_case_na:
        print(f"  dropped {n_case_na:,} rows with missing PIP (CASE / CASE-strict gaps)", file=sys.stderr)
    print(f"  wrote {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
