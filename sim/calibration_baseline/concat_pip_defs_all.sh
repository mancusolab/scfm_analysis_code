#!/bin/bash
# Merge the per-gene all-SNP PIP tables of the calibration baseline into
# results/sim_calibration_baseline/case_diagnostics/pip_defs_all.tsv, the
# SuSiE / CAFEH input of plot_calibration_canonical_updated.R.
# The per-gene files <prefix>.calibration_baseline.pip_defs_all.tsv are written
# by sim/_case/run_case_rerun_preview.sh with TAG=calibration_baseline
# (run_pip_definitions_on_sim_sweep_shared.py --all-snps).
#
#   bash concat_pip_defs_all.sh
# SRC / OUT overridable.
set -euo pipefail
SRC=${SRC:-/scratch1/$USER/case_rerun_preview/calibration_baseline}
OUT=${OUT:-/project2/nmancuso_8/users/crui/scfm_analysis_v2/results/sim_calibration_baseline/case_diagnostics/pip_defs_all.tsv}

files=("$SRC"/*.calibration_baseline.pip_defs_all.tsv)
[ -e "${files[0]}" ] || { echo "no per-gene pip_defs_all files in $SRC"; exit 1; }
mkdir -p "$(dirname "$OUT")"
head -1 "${files[0]}" > "$OUT"
for f in "${files[@]}"; do
    tail -n +2 "$f" >> "$OUT"
done
echo "Wrote $OUT (${#files[@]} files, $(($(wc -l < "$OUT") - 1)) rows)"
