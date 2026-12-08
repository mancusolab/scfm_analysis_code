"""False-positive summary of the genotype-shuffled permutation null
(docs/real_data_perm_null.md). Standard library only.

Every credible set reported on the permuted inputs is false, so the metric is a
false-positive RATE per method and arm: the
share of genes with >= 1 credible set (Wilson 95% interval) and the mean number
of credible sets per gene (normal 95% interval). No FDR: false / reported is 1.

Reads geno_perm/output/<arm>/counts/task_*.tsv (count_perm_sets.py rows) and the
real-data counts geno_perm/cs_count_4methods_wide.tsv. Since 2026-10-07 also the
CAFEH rows geno_perm/output/<arm>/counts_cafeh/task_*.tsv (submit_perm_null_cafeh.sh;
exploratory fifth series) and CAFEH's real-data set count from
01_run_methods/output/cafeh_activity/<gene>.cafeh.meta.tsv; genes without a CAFEH
row get NA for CAFEH and are excluded from its summary only.
Writes results/real_data_perm_null/perm_null_counts_per_gene.tsv and
perm_null_false_positive_summary.tsv.
Usage: python3 summarize_perm_null_geno.py
"""
import csv
import glob
import math
import os

V2 = "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
GP = f"{V2}/real_data/experiments/perm_null/geno_perm"
RES = f"{V2}/results/real_data_perm_null"
ARMS = ["stored", "recomputed"]
METHODS = {"scfm": "n_scfm", "mv_susie": "n_mvsusie", "susie": "n_susie_signal", "case": "n_case", "cafeh": "n_cafeh"}
CAFEH_REAL = f"{V2}/real_data/01_run_methods/output/cafeh_activity"

real = {r["gene"]: r for r in csv.DictReader(open(f"{GP}/cs_count_4methods_wide.tsv"), delimiter="\t")}
rows = []
for arm in ARMS:
    for f in sorted(glob.glob(f"{GP}/output/{arm}/counts/task_*.tsv")):
        rows += list(csv.DictReader(open(f), delimiter="\t"))
cafeh = {}
for arm in ARMS:
    for f in sorted(glob.glob(f"{GP}/output/{arm}/counts_cafeh/task_*.tsv")):
        for r in csv.DictReader(open(f), delimiter="\t"):
            cafeh[(r["gene"], arm)] = r["n_cafeh"]
for r in rows:
    r["n_cafeh"] = cafeh.get((r["gene"], r["arm"]), "NA")
    meta = f"{CAFEH_REAL}/{r['gene']}.cafeh.meta.tsv"
    real[r["gene"]]["n_cafeh"] = next(csv.DictReader(open(meta), delimiter="\t"))["n_cs"] if os.path.exists(meta) else "NA"

os.makedirs(RES, exist_ok=True)
cols = ["gene", "arm"] + list(METHODS.values()) + ["n_susie_sets", "case_status"] + [f"real_{c}" for c in METHODS.values()]
with open(f"{RES}/perm_null_counts_per_gene.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        r.update({f"real_{c}": real[r["gene"]][c] for c in METHODS.values()})
        fh.write("\t".join(r[c] for c in cols) + "\n")


def wilson(x, n, z=1.959964):
    p = x / n
    mid = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return mid - half, mid + half


out = ["arm", "method", "n_genes", "n_genes_not_finished", "n_genes_with_set", "share_genes_with_set",
       "share_lo", "share_hi", "n_sets", "mean_sets_per_gene", "mean_lo", "mean_hi", "max_sets"]
print(f"FALSE-POSITIVE SUMMARY (genotype donors permuted, covariates fixed; every credible set is false)\n"
      f"{'arm':12s}{'method':10s}{'genes':>7s}{'NA':>5s}{'>=1 set':>9s}{'share':>8s}{'95% interval':>18s}{'mean sets':>11s}{'max':>5s}")
with open(f"{RES}/perm_null_false_positive_summary.tsv", "w") as fh:
    fh.write("\t".join(out) + "\n")
    for arm in ARMS:
        sub = [r for r in rows if r["arm"] == arm]
        for method, col in METHODS.items():
            v = [int(r[col]) for r in sub if r[col] != "NA"]
            n = len(v)
            if n == 0:
                continue
            pos = sum(x > 0 for x in v)
            lo, hi = wilson(pos, n)
            mean = sum(v) / n
            se = math.sqrt(sum((x - mean) ** 2 for x in v) / (n - 1) / n) if n > 1 else 0.0
            vals = [arm, method, n, len(sub) - n, pos, pos / n, lo, hi, sum(v), mean,
                    max(mean - 1.959964 * se, 0.0), mean + 1.959964 * se, max(v)]
            fh.write("\t".join(f"{x:.6g}" if isinstance(x, float) else str(x) for x in vals) + "\n")
            print(f"{arm:12s}{method:10s}{n:>7d}{len(sub) - n:>5d}{pos:>9d}{pos / n:>8.4f}{f'[{lo:.4f}, {hi:.4f}]':>18s}{mean:>11.4f}{max(v):>5d}")
print(f"\nWrote {RES}/perm_null_false_positive_summary.tsv and perm_null_counts_per_gene.tsv")
