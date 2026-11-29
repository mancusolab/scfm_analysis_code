#!/bin/bash
# check_fdr_labels.sh -- enforce MASTER.md §9.2.1: simulation figures say "FDR",
# never "FDP" (advisor decision, 2026-09-24).
#
# Scans every figure-producing R script under sim/ (compare_methods_*.R,
# plot_*.R, and the shared sim/_style/ helpers) for a quoted string literal
# containing "FDP". Column / file names (fdp, *_fdp.tsv, mean_fdr) are
# lowercase and are NOT flagged; console diagnostics and vendor code are not
# scanned. Exits 1 with the offending lines if any are found, 0 otherwise.
#
# Called at the top of every run_plot_*_with_case.sh runner so a render with a
# stale label fails before Rscript starts. Safe on the login node (grep only).

set -u
SIM_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

offenders=$(
  find "$SIM_DIR" -path "$SIM_DIR/_vendor" -prune -o \
       \( -name 'compare_methods_*.R' -o -name 'plot_*.R' -o -path "$SIM_DIR/_style/*.R" \) \
       -type f -print0 \
  | xargs -0 grep -nE '"[^"]*FDP[^"]*"' 2>/dev/null
)

if [ -n "$offenders" ]; then
  echo "check_fdr_labels: FAIL -- figure label strings must read FDR, not FDP (MASTER.md §9.2.1):" >&2
  echo "$offenders" >&2
  exit 1
fi
# Main Figures 2 and 3 share one strip vocabulary (user decision 2026-10-09):
# "CS coverage", "CS FDR", "cell type FDR", "cell type power". The long forms
# that Figure 3 used until then must not come back in either figure's scripts.
long_forms=$(
  grep -nE '"(Coverage of credible set|FD[RP] of credible set|FD[RP] of causal cell type|Power of causal cell type)"' \
       "$SIM_DIR"/partially_shared/sweep_c/compare_methods_*.R \
       "$SIM_DIR"/all_shared/sweep_k/compare_methods_*.R 2>/dev/null
)
if [ -n "$long_forms" ]; then
  echo "check_fdr_labels: FAIL -- Figure 2/3 strips use the short titles (CS coverage, CS FDR, cell type FDR, cell type power):" >&2
  echo "$long_forms" >&2
  exit 1
fi

# Supplementary 2 x 2 / 2 x 3 figures use the same vocabulary as the main-figure
# strips (advisor feedback 2026-11-03): y titles "CS coverage" / "CS FDR", never a
# bare "Coverage" / "FDR". mixed_effects/base is dropped from the manuscript and
# hard-codes the old titles; it is excluded, as are the legacy 4-method
# compare_methods_*_final.R scripts (not manuscript figures).
bare_titles=$(
  find "$SIM_DIR" -path "$SIM_DIR/_vendor" -prune -o -path "$SIM_DIR/mixed_effects/base" -prune -o \
       \( -name 'compare_methods_*_with_case*.R' -o -path "$SIM_DIR/_style/*.R" \) \
       -type f -print0 \
  | xargs -0 grep -nE '(y_label|y) *= *"(FDR|Coverage)"' 2>/dev/null
)
if [ -n "$bare_titles" ]; then
  echo "check_fdr_labels: FAIL -- supplementary y titles must read \"CS FDR\" / \"CS coverage\" (MASTER.md §9.1 decision 2026-11-03):" >&2
  echo "$bare_titles" >&2
  exit 1
fi

echo "check_fdr_labels: OK -- no FDP display strings; Figure 2/3 strip titles consistent; supplementary y titles use CS FDR / CS coverage."
exit 0
