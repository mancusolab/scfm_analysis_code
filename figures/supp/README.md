# Supplementary figures

How to rebuild each figure in this folder. Paths, software and the `sbatch`
convention are the same as in [`figures/main/README.md`](../main/README.md).
The real-data figures (S1, S13 to S23) need the real-data fits listed there;
the five-method figures also need the CAFEH and CASE fits
(`real_data/01_run_methods/scripts/submit_cafeh_activity.sh`,
`submit_case_all.sh`).

| Figure | File | Content |
|---|---|---|
| S1 | `S1.perm_null_false_positive_recomputed_with_cafeh.png` | Permutation null, false-positive rate |
| S2 | `S2.pip_calibration_canonical_baseline_updated.png` | PIP calibration |
| S3 | `S3.sim_runtime_2panel.png` | Runtime per gene |
| S4 | `S4.sim_sweep_N_final_with_case.png` | All-shared simulation, sample size |
| S5 | `S5.sim_sweep_L_final_with_case.png` | All-shared simulation, number of causal variants |
| S6 | `S6.sim_sweep_h2g_final_with_case.png` | All-shared simulation, heritability |
| S7 | `S7.sim_sweep_rho_g_final_with_case.png` | All-shared simulation, genetic correlation |
| S8 | `S8.sim_sweep_rho_e_final_with_case.png` | All-shared simulation, residual correlation |
| S9 | `S9.sim_overspec_L_final_with_case.png` | Misspecified number of causal effects |
| S10 | `S10.sim_sweep_c_final_with_case_updated_ctpower_split_dashed_combined.png` | Partially shared simulation, cell type power zoomed |
| S11 | `S11.sim_me_sweep_c_final_with_case_combined.png` | One shared effect plus c cell-type-specific effects |
| S12 | `S12.sim_cts_strength_1s_final_with_case_combined.png` | One shared effect plus three cell-type-specific effects of varying size |
| S13 | `S13.methods_panelD_cs_count_per_egene.png` | Credible sets per eGene, scFM and mvSuSiE |
| S14 | `S14.scfm_tss_distance_signed.png` | scFM credible-set variants by signed distance to the TSS |
| S15 | `S15.methods_5methods_egenes.png` | eGenes per method |
| S16 | `S16.cs_per_celltype_4methods_own5.png` | Fine-mapped effects per cell type |
| S17 | `S17.ct_sign_concordance_moon.png` | Sign concordance of shared effects per cell type pair |
| S18 | `S18.ct_sharing_class_mvsusie.png` | mvSuSiE credible sets by sharing class |
| S19 | `S19.upset_celltype_susie_mvsusie.png` | Upset plots, SuSiE and mvSuSiE |
| S20 | `S20.characterizing_CT_sharing.png` | scFM effects by sharing class and per cell type |
| S21 | `S21.enrichment_OR_scfm_by_sharing_class.png` | scFM enrichment by sharing class |
| S22 | `S22.effect_pair_sharing_percent.png` | Sharing pattern between effects of the same eGene |
| S23 | `S23.ptpn2_active_celltypes_panelC.png` | PTPN2: active cell types, scFM and mvSuSiE |

## Rescoring step (simulation figures S4 to S9, S11, S12)

The simulation runners score scFM, SuSiE, CAFEH and mvSuSiE as they fit. The
figures read SuSiE and CAFEH PIPs and SuSiE credible-set sizes from a second
pass over the same replicates. `<tag>` is the tag of the run, given with each
figure below.

| Step | Script | Purpose |
|---|---|---|
| R1 | `sbatch --export=ALL,TAG=<tag> sim/_case/run_rescore_susie_cafeh.sh` | SuSiE PIP as the maximum across cell types, CAFEH PIP from the model, SuSiE credible-set size per signal |
| R2 | `bash sim/_case/concat_rescore_susie_cafeh.sh <tag>` | Merge the per-gene results |

## Figure S1

Scripts are in `real_data/experiments/perm_null/scripts/`.

| Step | Script | Purpose |
|---|---|---|
| 1 | `submit_select_discordant.sh` (runs `select_cs_discordant_genes.py`) | Gene list `geno_perm/genes_discordant.tsv` |
| 2 | `submit_perm_null_geno.sh` | Per gene: shuffle the genotype donors (`make_perm_inputs_geno.py`), fit scFM, SuSiE, mvSuSiE and CASE, count the credible sets (`count_perm_sets.py`, `cs_counts.py`) |
| 3 | `submit_perm_null_cafeh.sh` | The same permutations, CAFEH |
| 4 | `summarize_perm_null_geno.py` | `results/real_data_perm_null/perm_null_false_positive_summary.tsv` |
| 5 | `METHODS=scfm,mv_susie,susie,case,cafeh Rscript plot_perm_null_false_positive.R` | `output/real_data_perm_null/perm_null_false_positive_recomputed_with_cafeh.png` |

Step 2 fits mvSuSiE and SuSiE with
`real_data/01_run_methods/scripts/run_mvSuSiE_on_real_data.r` and
`run_susie_celltype_cs.R`.

## Figure S2

Scripts are in `sim/calibration_baseline/` unless a folder is given.

| Step | Script | Purpose |
|---|---|---|
| 1 | `run_sim_calibration_baseline.sh` (runs `sim_pheno_calibration_baseline.py`) | Simulate; fit scFM, SuSiE and CAFEH |
| 2 | `run_mvSuSiE_calibration_baseline.sh` | Fit mvSuSiE |
| 3 | `concat_calibration_baseline.sh` (runs `aggregate_per_snp_pip.py`) | `per_snp_pip_long.tsv` |
| 4 | `run_CASE_rerun_stage2.sh` (tasks in `case_rerun_stage2_tasks.tsv`), then `summarize_case_rerun_stage2.R` | CASE with the null-SNP correlation matrix: `case_rerun_stage2_pips.tsv` |
| 5 | `sbatch --export=ALL,TAG=calibration_baseline,WHAT=pips sim/_case/run_case_rerun_preview.sh`, then `concat_pip_defs_all.sh` | SuSiE and CAFEH PIP definitions on all SNPs: `pip_defs_all.tsv` |
| 6 | `plot_calibration_canonical_updated.R` | `output/sim_calibration_baseline/pip_calibration_canonical_baseline_updated.png` |

## Figure S3

| Step | Script | Purpose |
|---|---|---|
| 1 | Figure 2, step 10 (`sim/all_shared/sweep_k/timing/`) | Runtime per gene |
| 2 | `sim/all_shared/runtime/plot_runtime_2panel.R` | `output/sim_all_shared/sim_runtime_2panel.png` |

## Figures S4 to S8

Scripts are in `sim/all_shared/sweep_<x>/`, where `<x>` is `N` (S4), `L` (S5),
`h2g` (S6), `rho_g` (S7) or `rho_e` (S8). The tag is `sweep_<x>_final`.

| Step | Script | Purpose |
|---|---|---|
| 1 | `run_sweep_<x>_final.sh` (runs `sim/sim_pheno_sweep_shared.py`) | Simulate; fit scFM, SuSiE and CAFEH |
| 2 | `run_mvSuSiE_sweep_<x>_final.sh` | Fit mvSuSiE |
| 3 | `run_CASE_sweep_<x>_final.sh` | Fit CASE |
| 4 | `concat_sweep_<x>_final.sh`, `concat_CASE_sweep_<x>_final.sh` | Merge the per-gene results |
| 5 | Rescoring steps R1 and R2 | SuSiE and CAFEH PIPs |
| 6 | `sbatch --export=ALL,TAG=sweep_<x>_final sim/_case/run_cs_signal_fdr_supp.sh` | Credible-set FDR per signal, SuSiE and CASE |
| 7 | `run_ctact_python_sweep_<x>.sh`, `run_ctact_r_sweep_<x>.sh` | Active cell types per method |
| 8 | `sim/_case/render_supp_sweeps_signal_fdr.sh` | All five sweeps: merge the step 6 tables |
| 9 | `sim/all_shared/finish_ctact_supp.sh` | All five sweeps: merge and score cell type power (`score_celltype_power_supp.py`), then draw `output/sim_all_shared/sim_sweep_<x>_final_with_case.png` |

## Figure S9

Scripts are in `sim/all_shared/overspec_L/`. The tag is `overspec_L_final`.

| Step | Script | Purpose |
|---|---|---|
| 1 | `run_overspec_L_final.sh` (runs `sim_pheno_overspec_L_final.py`) | Simulate; fit scFM, SuSiE and CAFEH |
| 2 | `run_mvSuSiE_overspec_L_final.sh`, `run_CASE_overspec_L_final.sh` | Fit mvSuSiE and CASE |
| 3 | `run_rescore_susie_ct_cs_overspec_L_final.sh`, `run_rescore_case_ct_cs_overspec_L_final.sh` | Credible sets per cell type, SuSiE and CASE |
| 4 | `concat_overspec_L_final.sh`, `concat_CASE_overspec_L_final.sh`, `concat_ct_cs_overspec_L_final.sh` | Merge the per-gene results |
| 5 | Rescoring steps R1 and R2 | SuSiE and CAFEH PIPs, SuSiE signals |
| 6 | `run_ctact_python_overspec_L.sh`, `run_ctact_r_overspec_L.sh` | Active cell types per method |
| 7 | `finish_ctact_overspec_L.sh` | Merge and score cell type power, then draw `output/sim_all_shared/sim_overspec_L_final_with_case.png` |

## Figure S10

Figure 3, steps 1 to 10, then:

| Step | Script | Purpose |
|---|---|---|
| 1 | `CT_POWER_SPLIT=1 CT_POWER_SPLIT_STYLE=dashed Rscript sim/partially_shared/sweep_c/compare_methods_sweep_c_final_with_case_preview.R` | Simulation block with the split cell type power axis |
| 2 | `python sim/_case/combine_with_case_updated.py sweep_c_final _ctpower_split_dashed` | `output/sim_partially_shared/sim_sweep_c_final_with_case_updated_ctpower_split_dashed_combined.png` |

## Figure S11

Scripts are in `sim/mixed_effects/sweep_c_final/`. The tag is
`me_sweep_c_final`.

| Step | Script | Purpose |
|---|---|---|
| 1 | `run_me_sweep_c_final.sh` (runs `sim/mixed_effects/base/sim_pheno_mixed_effects.py`) | Simulate; fit scFM, SuSiE and CAFEH |
| 2 | `run_mvSuSiE_me_sweep_c_final.sh`, `run_CASE_me_sweep_c_final.sh` | Fit mvSuSiE and CASE |
| 3 | `concat_me_sweep_c_final.sh`, `concat_CASE_me_sweep_c_final.sh` | Merge the per-gene results |
| 4 | Rescoring steps R1 and R2 | SuSiE and CAFEH PIPs, SuSiE signals |
| 5 | `compare_methods_me_sweep_c_final_with_case.R` | Simulation block |
| 6 | `combine_me_sweep_c_final_with_case.py` | `output/sim_mixed_effects/sim_me_sweep_c_final_with_case_combined.png` |

## Figure S12

Scripts are in `sim/partially_shared/cts_strength/`. The tag is
`cts_strength_1s_final`; the parameter grid is
`sim_params_cts_strength_1s_final.tsv`.

| Step | Script | Purpose |
|---|---|---|
| 1 | `run_cts_strength_1s_final.sh` (runs `sim_pheno_cts_strength_final.py`) | Simulate; fit scFM, SuSiE and CAFEH |
| 2 | `run_mvSuSiE_cts_strength_1s_final.sh`, `run_CASE_cts_strength_1s_final.sh` | Fit mvSuSiE and CASE |
| 3 | Rescoring step R1 | SuSiE and CAFEH PIPs, SuSiE signals |
| 4 | `finish_cts_strength_1s_final.sh` | Merge the per-gene results (including R2), then draw the simulation block |
| 5 | `combine_cts_strength_1s_final_with_case.py` | `output/sim_partially_shared/sim_cts_strength_1s_final_with_case_combined.png` |

Steps 6 of S11 and 5 of S12 join the simulation block to its panel A drawing
in `figures/illustrations/`.

## Figures S13 to S20, S22 and S23

One job draws these figures:
`real_data/08_method_comparison/scripts/build_supp_real_data.sh`. It needs the
Figure 4 tables (Figure 4, step 4) and the Figure 5 refit (Figure 5, step 1),
and writes a copy of every figure to `output/real_data/supp/` under its S
number. Scripts are in `real_data/`.

| Figure | Scripts |
|---|---|
| S13 | `08_method_comparison/scripts/plot_panelD_cs_count.R` with `METHODS=scfm,mv_susie` |
| S14 | `06_tss_distance/scripts/aggregate_tss_distance_cs_permethod.py`, `summarize_tss_bins_cs_permethod.py`, `plot_scfm_tss_signed_standalone.R` |
| S15 | `08_method_comparison/scripts/aggregate_5methods_egenes_cscount.py`, `plot_5methods_egenes_cscount.R` |
| S16 | `06_entropy/scripts/aggregate_cs_by_celltype_4methods.py`, `restrict_cs_by_celltype_to_own_egenes.py`, `plot_cs_per_celltype_4methods.R` |
| S17 | `12_ct_sharing/scripts/aggregate_ct_sign_concordance.py`, `plot_ct_sign_concordance_moon.R` |
| S18 | `06_entropy/scripts/build_membership_susie_mvsusie.py`, `plot_sharing_class_methods.R` |
| S19 | `06_entropy/scripts/build_membership_susie_mvsusie.py`, `plot_upset_celltype_methods.R` |
| S20 | `06_entropy/scripts/plot_characterizing_ct_sharing.R` |
| S22 | `06_entropy/scripts/classify_effect_pair_sharing.py`, `plot_effect_pair_sharing.R` |
| S23 | `10_case_studies/PTPN2/scripts/crop_celltype_icons.py`, `plot_ptpn2_active_celltypes.py` |

## Figure S21

Scripts are in `real_data/`.

| Step | Script | Purpose |
|---|---|---|
| 1 | `05_enrichment/scripts/submit_enrichment.sh` with `GENE_LIST` and `OUT_DIR` set as in the header of step 2 | Enrichment per gene for the scFM eGenes outside the Figure 4 gene list |
| 2 | `08_method_comparison/scripts/build_supp_enrichment_sharing_class.sh` | Stack the per-gene tables, run `meta_by_sharing_class.py` and `plot_enrichment_sharing_class.R`: `05_enrichment/output/sharing_class/enrichment_OR_scfm_by_sharing_class.png` |
