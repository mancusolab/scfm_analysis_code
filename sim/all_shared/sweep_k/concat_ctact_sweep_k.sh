#!/bin/bash
# Concat per-gene/per-line ct_activity TSVs (Python leg scfm/susie/cafeh +
# R leg mv_susie/case) for the all-shared sweep_k grid into one long table for
# the Power-of-causal-cell-type scorer. Plain bash; run after both arrays finish.

shopt -s nullglob

output_dir="/project2/nmancuso_8/users/crui/scfm_analysis_v2/results/sim_all_shared"
data_dir="/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G"

mkdir -p "$output_dir"
out="$output_dir/sweep_k_ct_activity_allgenes.tsv"
> "$out"

header_written=0
n_py=0
n_r=0
for f in "$data_dir"/ENSG*/*.ctact_sweepk.ct_activity.tsv "$data_dir"/ENSG*/*.ctact_sweepk.ct_activity.r.tsv; do
    if [ "$header_written" -eq 0 ]; then
        head -n 1 "$f" >> "$out"
        header_written=1
    fi
    tail -n +2 "$f" >> "$out"
    case "$f" in
        *.ct_activity.r.tsv) n_r=$((n_r + 1)) ;;
        *) n_py=$((n_py + 1)) ;;
    esac
done

n_rows=$(($(wc -l < "$out") - 1))
echo "Wrote $out  data_rows=$n_rows  python_files=$n_py  r_files=$n_r"
echo "Expect data_rows = 200 genes x 5 k-lines x k cell_types x 5 methods"
echo "  = 200 x (5+7+9+11+13) x 5 = 200 x 45 x 5 = 45000"
