"""Summarize per-method CS-member SNPs per |distance| bin.

Universe = each method's own pruned eGene set (NOT the 4-way consensus).
Within-method fractions sum to 1 per method.

Bins: <5kb, 5kb-100kb, >100kb (using |distance_to_tss|).
"""

import os
import pandas as pd

ROOT     = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/05_tss_distance"
# IN_TSV / OUT_CSV overridable from the environment for drafts.
IN_TSV   = os.environ.get("IN_TSV",  f"{ROOT}/output/all_cs_pip_with_tss_distance_permethod.tsv")
OUT_CSV  = os.environ.get("OUT_CSV", f"{ROOT}/output/tss_distance_bins_summary_cs_permethod.csv")


def label_bin(a):
    if a < 5000:
        return "<5kb"
    if a <= 100000:
        return "5kb-100kb"
    return ">100kb"


def main():
    print(f"Reading {IN_TSV} (chunked)...")
    counts = {}
    rows_read = 0
    for chunk in pd.read_csv(
        IN_TSV, sep="\t",
        usecols=["method", "distance_to_tss"],
        chunksize=2_000_000,
    ):
        rows_read += len(chunk)
        chunk["bin"] = chunk["distance_to_tss"].abs().map(label_bin)
        for (m, b), n in chunk.groupby(["method", "bin"]).size().items():
            counts[(m, b)] = counts.get((m, b), 0) + int(n)
        print(f"  read {rows_read:,}")

    rows = [{"method": m, "bin": b, "n": n} for (m, b), n in counts.items()]
    out = pd.DataFrame(rows)
    totals = out.groupby("method")["n"].transform("sum")
    out["fraction"] = out["n"] / totals
    out = out.sort_values(["method", "bin"]).reset_index(drop=True)
    out.to_csv(OUT_CSV, index=False)
    print(f"Wrote {OUT_CSV}\n")
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
