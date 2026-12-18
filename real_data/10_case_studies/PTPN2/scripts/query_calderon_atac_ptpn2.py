#!/usr/bin/env python3
"""
Calderon et al. 2019 immune ATAC atlas (GEO GSE118189) at the PTPN2 SNP
rs559406 (chr18:12,857,002, hg19).

Counts matrix: rows = hg19 peaks (chr_start_end, union peak set across all
populations), columns = <donor>-<population>-<U|S>. Each sample is
CPM-normalised over all peaks, samples are averaged within population and
populations within the OneK1K-level cell type. Unlike the SPINK2 query,
resting (-U) and stimulated (-S) samples are both reported.

Reports the peak that contains the SNP, or if none, the nearest peak on each
side, and for scale the strongest peak within 50 kb.
Output: PTPN2/output/ptpn2_calderon_atac.tsv (peaks at the SNP) and
        PTPN2/output/ptpn2_calderon_atac_peaks_50kb.tsv (all peaks within 50 kb)
"""
import gzip

import numpy as np
import pandas as pd

ROOT = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/10_case_studies"
IN = f"{ROOT}/data/atac_calderon/GSE118189_ATAC_counts.txt.gz"
OUT = f"{ROOT}/PTPN2/output/ptpn2_calderon_atac.tsv"
CHR, SNP = "chr18", 12857002
CT_MAP = {
    "CD4 T": ["Naive_Teffs", "Memory_Teffs", "Effector_CD4pos_T", "Follicular_T_Helper",
              "Th1_precursors", "Th2_precursors", "Th17_precursors", "Naive_Tregs", "Memory_Tregs",
              "Regulatory_T"],
    "CD8 T": ["Naive_CD8_T", "CD8pos_T", "Central_memory_CD8pos_T", "Effector_memory_CD8pos_T"],
    "NK": ["Immature_NK", "Mature_NK", "Memory_NK"],
    "naive B": ["Naive_B"],
    "B (other)": ["Mem_B", "Bulk_B", "Plasmablasts"],
    "monocyte": ["Monocytes"],
    "DC": ["Myeloid_DCs", "pDCs"],
}

with gzip.open(IN, "rt") as f:
    samples = f.readline().rstrip("\n").split("\t")
    totals = np.zeros(len(samples))
    rows = {}
    for line in f:
        p = line.rstrip("\n").split("\t")
        v = np.asarray(p[1:], dtype=float)
        totals += v
        if p[0].startswith(CHR + "_"):
            _, s, e = p[0].split("_")
            if SNP - 50_000 <= int(e) and int(s) <= SNP + 50_000:
                rows[p[0]] = (int(s), int(e), v)
cpm_factor = 1e6 / totals
print(f"{len(samples)} samples; {len(rows)} peaks within 50 kb of {CHR}:{SNP:,}")


def ct_cpm(v, state):
    out = {}
    cpm = v * cpm_factor
    for ct, pops in CT_MAP.items():
        per_pop = []
        for pop in pops:
            idx = [i for i, s in enumerate(samples) if s.split("-", 1)[1] == f"{pop}-{state}"]
            if idx:
                per_pop.append(cpm[idx].mean())
        out[ct] = (float(np.mean(per_pop)) if per_pop else np.nan, len(per_pop))
    return out


peaks = sorted(rows.items(), key=lambda kv: kv[1][0])
inside = [(k, s, e, v) for k, (s, e, v) in peaks if s <= SNP <= e]
left = [(k, s, e, v) for k, (s, e, v) in peaks if e < SNP]
right = [(k, s, e, v) for k, (s, e, v) in peaks if s > SNP]
chosen = [("contains SNP", *x) for x in inside]
if not inside:
    if left:
        chosen.append(("nearest upstream-coordinate peak", *left[-1]))
    if right:
        chosen.append(("nearest downstream-coordinate peak", *right[0]))
strong = max(peaks, key=lambda kv: (kv[1][2] * cpm_factor).mean())
chosen.append(("strongest peak within 50 kb", strong[0], *strong[1]))

recs = []
for role, pk, s, e, v in chosen:
    dist = 0 if s <= SNP <= e else min(abs(SNP - s), abs(SNP - e))
    print(f"\n{role}: {pk} (width {e - s} bp, {dist} bp from the SNP)")
    print(f"   {'cell type':12s} {'resting':>9s} {'stimulated':>11s}   CPM")
    u, st = ct_cpm(v, "U"), ct_cpm(v, "S")
    for ct in CT_MAP:
        print(f"   {ct:12s} {u[ct][0]:9.2f} {st[ct][0]:11.2f}")
        recs.append({"role": role, "peak": pk, "dist_bp": dist, "cell_type": ct,
                     "cpm_resting": u[ct][0], "n_pop_resting": u[ct][1],
                     "cpm_stimulated": st[ct][0], "n_pop_stimulated": st[ct][1]})
pd.DataFrame(recs).to_csv(OUT, sep="\t", index=False, float_format="%.3f")
print(f"\nwrote {OUT}")

# every peak within 50 kb, for the track figure (plot_ptpn2_atac_tracks.R)
allrecs = []
for pk, (s_, e_, v) in peaks:
    u, st = ct_cpm(v, "U"), ct_cpm(v, "S")
    for ct in CT_MAP:
        allrecs.append({"peak": pk, "start": s_, "end": e_, "cell_type": ct,
                        "cpm_resting": u[ct][0], "cpm_stimulated": st[ct][0]})
OUT_ALL = OUT.replace(".tsv", "_peaks_50kb.tsv")
pd.DataFrame(allrecs).to_csv(OUT_ALL, sep="\t", index=False, float_format="%.3f")
print(f"wrote {OUT_ALL}")
