"""Credible sets one gene's four methods reported on genotype-shuffled inputs
(docs/real_data_perm_null.md); every one is a false positive. Count
definitions: cs_counts.py, the same as the real-data selection.

Reads the per-gene scratch tree written by submit_perm_null_geno.sh:
  <data>/<arm>/<ID>/                 permuted inputs + mvSuSiE / SuSiE outputs
  <data>/results/<arm>/case/         CASE outputs
  <data>/results/<arm>/scfm/s0/      scFM outputs
Prints one TSV row (--header: the header line only); NA = method did not finish.
Also writes <data>/<arm>/<ID>/<ID>.susie.cs_ct.tsv (pooled per-cell-type sets).
Usage: python count_perm_sets.py <ID> <arm> <data> | --header
"""
import os
import sys

COLS = ["gene", "arm", "n_scfm", "n_mvsusie", "n_susie_signal", "n_susie_sets", "n_case", "case_status"]
if sys.argv[1] == "--header":
    print("\t".join(COLS))
    sys.exit(0)

from cs_counts import nohead_count, scfm_count, susie_sets, susie_signal_count  # noqa: E402

ID, arm, data = sys.argv[1:4]
gdir = f"{data}/{arm}/{ID}"
res = f"{data}/results/{arm}"

case_status = "missing"
meta = f"{res}/case/{ID}.case.meta.tsv"
if os.path.exists(meta):
    head, vals = [l.rstrip("\n").split("\t") for l in open(meta)][:2]
    case_status = dict(zip(head, vals))["status"]
susie = susie_signal_count(gdir, ID) or {"n_signal": None, "n_sets": None}
long = susie_sets(gdir, ID)
if long is not None:
    long.to_csv(f"{gdir}/{ID}.susie.cs_ct.tsv", sep="\t", index=False)

row = {"gene": ID, "arm": arm,
       "n_scfm": scfm_count(f"{res}/scfm/s0/{ID}.check_null.cs.tsv"),
       "n_mvsusie": nohead_count(f"{gdir}/{ID}.mvsusie.perm.res.cs.pip.r.tsv"),
       "n_susie_signal": susie["n_signal"], "n_susie_sets": susie["n_sets"],
       "n_case": nohead_count(f"{res}/case/{ID}.case.res.cs.pip.tsv"),
       "case_status": case_status}
print("\t".join("NA" if row[c] is None else str(row[c]) for c in COLS))
