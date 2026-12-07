# Main figures

How to rebuild each figure in this folder. Figure 1 is a hand-drawn schematic
and has no script.

Run the steps of a figure in the order given. Scripts named `submit_*.sh` or
`run_*.sh` are SLURM jobs (`sbatch`); the others run directly.

**Paths.** The scripts use absolute paths:
`/project2/nmancuso_8/users/crui/scfm_analysis_v2` for this repository, and
`/project2/nmancuso_8/users/crui/scfm_analysis` for the simulation inputs and
the gene annotation. Change them to your own copy of the data before running.

**Software.** Python steps use the `scfm_new` conda environment. R steps use
R 4.4.2 (`run_stratified.sh` loads R 4.3.1).

| Figure | File | Content |
|---|---|---|
| 2 | `2.sim_all_shared_benchmark.png` | All-shared simulation |
| 3 | `3.sim_partially_shared_sweep_c.png` | Partially shared simulation |
| 4 | `4.methods_comparison.png` | SuSiE, mvSuSiE and scFM on OneK1K |
| 5 | `5.ct_sharing_tss_distance.png` | Effect sharing by distance to TSS |
| 6 | `6.ct_sharing_class_upset.png` | Sharing class and upset plot |
| 8 | `8.ptpn2_locus_scfm_effect.png` | PTPN2 case study |

## Real-data fits (needed for Figures 4, 5, 6 and 8)

Scripts are in `real_data/`.

| Step | Script | Writes |
|---|---|---|
| 1 | `00_preprocessing/scripts/submit_corrected_inputs.sh` (runs `experiments/resid_fix_pilot/scripts/make_corrected_inputs.py`) | `00_preprocessing/output/inputs_corrected/` |
| 2 | `01_run_methods/scripts/submit_scfm_unified.sh` | `01_run_methods/output/scfm/` |
| 3 | `01_run_methods/scripts/submit_susie_unified.sh` | `01_run_methods/output/susie/` |
| 4 | `01_run_methods/scripts/submit_mvsusie_unified.sh` | `01_run_methods/output/mvsusie/` |

## Figures 2 and 3

Scripts are in `sim/`. `<x>` is `k` for Figure 2 (`all_shared/sweep_k/`) and
`c` for Figure 3 (`partially_shared/sweep_c/`).

| Step | Script | Purpose |
|---|---|---|
| 1 | `run_sweep_<x>_final.sh` (runs `sim_pheno_sweep_shared.py`) | Simulate; fit scFM, SuSiE and CAFEH |
| 2 | `run_mvSuSiE_sweep_<x>_final.sh` | Fit mvSuSiE |
| 3 | `run_CASE_sweep_<x>_final.sh` | Fit CASE |
| 4 | `concat_sweep_<x>_final.sh`, `concat_CASE_sweep_<x>_final.sh` | Merge the per-gene results |
| 5 | `_case/run_case_rerun_preview.sh`, `_case/concat_case_rerun_preview.sh` | CASE with the null-SNP correlation matrix; PIP definitions |
| 6 | `_case/run_rescore_susie_cafeh.sh`, `_case/concat_rescore_susie_cafeh.sh` | Rescore SuSiE and CAFEH |
| 7 | `_case/run_cs_size_preview.sh` | Credible set size and FDR per signal |
| 8 | `_case/run_ctact_case_rerun_preview.sh` | Active cell types for CASE |
| 9 | Figure 2 only: `all_shared/sweep_k/run_ctact_python_sweep_k.sh`, `run_ctact_r_sweep_k.sh`, `concat_ctact_sweep_k.sh` | Cell type power |
| 10 | Figure 2 only: `all_shared/sweep_k/timing/run_timing_sweep_k.sh`, `extract_case_timing.sh` | Runtime per gene |
| 11 | `_case/render_fig23_signal_fdr.sh` | Both figures: `output/sim_all_shared/sim_sweep_k_final_with_case_updated_combined.png`, `output/sim_partially_shared/sim_sweep_c_final_with_case_updated_combined.png` |

Step 11 joins each simulation block to its panel A drawing in
`figures/illustrations/`.

## Figure 4

Scripts are in `real_data/`.

| Step | Script | Writes |
|---|---|---|
| 1 | `05_enrichment/scripts/submit_enrichment.sh` | Enrichment per gene (panel D) |
| 2 | `experiments/finngen_replication/scripts/download_finngen_l1_nominal.sh`, `submit_harmonise.sh`, `submit_replication.sh` (see `plan.md`) | `experiments/finngen_replication/output/replication/` (panel F) |
| 3 | `06_entropy/scripts/aggregate_entropy.py`, `compute_membership.py` | `06_entropy/output/effect_celltype_membership.tsv` (panel E) |
| 4 | `08_method_comparison/scripts/build_fig45_unified_draft.sh` | eGene calls, panel tables, then `plot_fig4.R` → `08_method_comparison/output/unified_2026_11/figures/methods_fig4_combined.png` |

## Figure 5

Scripts are in `real_data/12_ct_sharing/scripts/`. `<dir>` is
`real_data/12_ct_sharing/output/stratified_10k50k`.

| Step | Script | Writes |
|---|---|---|
| 1 | `submit_scfm_covar.sh` | `output/per_gene/` (scFM refit with the effect covariance) |
| 2 | `check_entropy_regression.py` | Check: the refit matches the Figure 6 fit |
| 3 | `aggregate_ct_sharing.py`, `plot_ct_sharing_heatmap.R` | `output/ct_sharing_matrix.tsv`, `ct_sharing_lineage_stats.tsv` |
| 4 | `run_stratified.sh` | `<dir>/` (sharing by distance stratum) |
| 5 | `Rscript plot_ct_sharing_tss_delta.R <dir> --vs-all --short-labels` | `<dir>/ct_sharing_tss_vs_all_short_long.tsv` |
| 6 | Step 5 command plus `--row=top --compact --lineage-panel`, then plus `--row=bottom --compact --lineage-panel` | Panels A, B and D |
| 7 | `Rscript plot_ct_sharing_lineage_class.R <dir>` | Panel C |
| 8 | `python stack_fig5.py <dir> --lineage-class` | `<dir>/ct_sharing_tss_vs_all_short_combined_lineage.png` |

## Figure 6

Scripts are in `real_data/06_entropy/scripts/`.

| Step | Script | Writes |
|---|---|---|
| 1 | `aggregate_entropy.py` | `output/all_effects_entropy.tsv` |
| 2 | `compute_membership.py` | `output/effect_celltype_membership.tsv` |
| 3 | `plot_upset_celltype.R` | `output/ct_sharing_class_upset.png` |

## Figure 8

Scripts are in `real_data/10_case_studies/PTPN2/scripts/`.

| Step | Script | Writes |
|---|---|---|
| 1 | `coloc_dand2025.py` | `output/dand2025_gwas_plot.tsv` |
| 2 | `Rscript plot_ptpn2_gwas_eqtl_locus.R 12650000 13050000 NA bar` | `output/ptpn2_locus_scfm_bar.png` |

Step 2 also reads `output/locus_ptpn2_marginal.tsv`, the marginal association
per cell type at the locus. That table is an input and is not rebuilt here.
