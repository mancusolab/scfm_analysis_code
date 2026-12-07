#!/bin/bash
# Parse CASE per-(gene,k) runtime from the sweep_k_final CASE run logs
# (array 4171586). Each line looks like:
#   Done CASE: ENSG00000186092 line=1 k=5 C=5  acc=... fdp=... n_cs=3  time=7.5s
# Emits a tidy TSV: gene<TAB>k<TAB>method<TAB>time_sec  (method = case).

LOGDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/all_shared/sweep_k
OUT=$LOGDIR/timing/results/case_timing.tsv
mkdir -p "$(dirname "$OUT")"

echo -e "gene\tk\tmethod\ttime_sec" > "$OUT"
grep -h "Done CASE:" "$LOGDIR"/slurm-4171586_*.out 2>/dev/null | \
  sed -E 's/.*Done CASE: ([^ ]+) line=[0-9]+ k=([0-9]+).*time=([0-9.]+)s.*/\1\t\2\tcase\t\3/' \
  >> "$OUT"

echo "wrote $OUT  ($(($(wc -l < "$OUT") - 1)) rows)"
