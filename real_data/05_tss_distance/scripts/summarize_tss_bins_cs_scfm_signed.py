"""Summarize scFM CS-member SNPs into 50 signed |distance to TSS| bins
spanning -500kb to +500kb (covers >99.7% of scFM rows; long tail dropped).

Same slice as `summarize_tss_bins_cs_scfm50.py` (scFM CS-member SNPs from
the per-method aggregated TSV, no PIP threshold), but now keeps the sign
of `distance_to_tss` so the plot can show upstream-of-TSS vs
downstream-of-TSS asymmetry.

Output schema: bin_idx (1..50), bin_lo_kb, bin_hi_kb, bin_mid_kb,
n, fraction (sums to 1 over the 50 retained bins).
"""

import pandas as pd
import numpy as np

ROOT     = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/05_tss_distance"
IN_TSV   = f"{ROOT}/output/all_cs_pip_with_tss_distance_permethod.tsv"
OUT_CSV  = f"{ROOT}/output/tss_distance_bins50_summary_scfm_signed.csv"

NBINS    = 50
LO_KB    = -500
HI_KB    = 500


def main():
    print(f"Reading {IN_TSV} (chunked, scFM rows only)...")
    edges = np.linspace(LO_KB * 1000, HI_KB * 1000, NBINS + 1)  # in bp
    counts = np.zeros(NBINS, dtype=np.int64)
    n_dropped = 0
    rows_read = 0

    for chunk in pd.read_csv(
        IN_TSV, sep="\t",
        usecols=["method", "distance_to_tss"],
        chunksize=2_000_000,
    ):
        chunk = chunk[chunk["method"] == "scfm"]
        rows_read += len(chunk)
        d = chunk["distance_to_tss"].to_numpy()
        in_range = (d >= edges[0]) & (d < edges[-1])
        n_dropped += int((~in_range).sum())
        idx = np.digitize(d, edges[1:-1], right=False)
        for b in range(NBINS):
            counts[b] += int(((idx == b) & in_range).sum())
        print(f"  read scfm rows {rows_read:,} (out-of-range so far: {n_dropped:,})")

    bin_lo_kb  = (edges[:-1] / 1000).astype(int)
    bin_hi_kb  = (edges[1:]  / 1000).astype(int)
    bin_mid_kb = (bin_lo_kb + bin_hi_kb) / 2.0
    total = int(counts.sum())
    out = pd.DataFrame({
        "bin_idx":    np.arange(1, NBINS + 1),
        "bin_lo_kb":  bin_lo_kb,
        "bin_hi_kb":  bin_hi_kb,
        "bin_mid_kb": bin_mid_kb,
        "n":          counts,
        "fraction":   counts / total if total > 0 else 0.0,
    })
    out.to_csv(OUT_CSV, index=False)
    print(f"\nWrote {OUT_CSV}")
    print(f"  scFM rows in range [{LO_KB}, {HI_KB}) kb : {total:,}")
    print(f"  scFM rows dropped (out of range)         : {n_dropped:,}")
    print(f"  total scFM rows                            : {total + n_dropped:,}")


if __name__ == "__main__":
    main()
