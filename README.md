# scfm_analysis

Companion analysis repository for the **scFM** (single-cell Fine Mapping) method
paper. This repo hosts the simulation and real-data pipelines used to evaluate
scFM against per-cell-type SuSiE, CAFEH, mvSuSiE, and CASE.

## Repo map

```
docs/                    Design docs (see MASTER.md first)
sim/                     Simulation pipelines (per-experiment subdirs)
real_data/               OneK1K real-data pipeline
figures/                 Final, human-verified figures only
results/                 Aggregated TSVs per analysis
```

## Reproducing the main figures

Figure 1 is a hand-drawn schematic. Each other main figure in `figures/main/`
is built by the scripts below, run in the order given. SLURM array scripts
(`submit_*.sh`, `run_*.sh`) are submitted with `sbatch`; the rest run directly.

Paths are absolute (`/project2/nmancuso_8/users/crui/scfm_analysis_v2`, plus
simulation inputs and gene annotation under `.../crui/scfm_analysis`). Set them
to your own copy of the data before running. Python steps use the `scfm_new`
conda environment; R steps use R 4.4.2 (`run_stratified.sh` loads R 4.3.1).

### Shared real-data fits (Figures 4, 5, 6, 8)

1. `real_data/00_preprocessing/scripts/submit_corrected_inputs.sh` (calls
   `experiments/resid_fix_pilot/scripts/make_corrected_inputs.py`)
2. `real_data/01_run_methods/scripts/submit_{scfm,susie,mvsusie}_unified.sh`

### Figure 2 (all-shared simulation) and Figure 3 (partially shared simulation)

Figure 2 uses `sim/all_shared/sweep_k/`, Figure 3 `sim/partially_shared/sweep_c/`.

1. Simulate and fit scFM, SuSiE, CAFEH: `run_sweep_{k,c}_final.sh`
   (`sim/sim_pheno_sweep_shared.py`); mvSuSiE: `run_mvSuSiE_sweep_{k,c}_final.sh`;
   CASE: `run_CASE_sweep_{k,c}_final.sh`; then `concat_*.sh`
2. Locked scoring, `sim/_case/`: `run_case_rerun_preview.sh`,
   `run_rescore_susie_cafeh.sh`, `run_cs_size_preview.sh`,
   `run_ctact_case_rerun_preview.sh`, then the matching `concat_*.sh`
3. Cell type power (Figure 2): `sweep_k/run_ctact_python_sweep_k.sh`,
   `run_ctact_r_sweep_k.sh`, `concat_ctact_sweep_k.sh`
4. Runtime strip (Figure 2): `sweep_k/timing/run_timing_sweep_k.sh`,
   `extract_case_timing.sh`
5. Render both figures: `sim/_case/render_fig23_signal_fdr.sh`

### Figure 4 (method comparison)

1. `real_data/05_enrichment/scripts/submit_enrichment.sh`
2. `real_data/experiments/finngen_replication/scripts/download_finngen_l1_nominal.sh`,
   `submit_harmonise.sh`, `submit_replication.sh` (see `plan.md`)
3. `real_data/06_entropy/scripts/aggregate_entropy.py`, `compute_membership.py`
4. `real_data/08_method_comparison/scripts/build_fig45_unified_draft.sh`
   (eGene calls, aggregation, meta-analysis, then `plot_fig4.R`)

### Figure 5 (effect sharing by distance to TSS)

All in `real_data/12_ct_sharing/scripts/`; `<dir>` is `output/stratified_10k50k`.

1. `submit_scfm_covar.sh`, then `check_entropy_regression.py`
2. `aggregate_ct_sharing.py`, `plot_ct_sharing_heatmap.R`
3. `run_stratified.sh`
4. `Rscript plot_ct_sharing_tss_delta.R <dir> --vs-all --short-labels`
5. The same command with `--row=top --compact --lineage-panel`, then with
   `--row=bottom --compact --lineage-panel`
6. `Rscript plot_ct_sharing_lineage_class.R <dir>`
7. `python stack_fig5.py <dir> --lineage-class`

### Figure 6 (sharing class and upset plot)

In `real_data/06_entropy/scripts/`: `aggregate_entropy.py`,
`compute_membership.py`, `plot_upset_celltype.R`.

### Figure 8 (PTPN2)

In `real_data/10_case_studies/PTPN2/scripts/`: `coloc_dand2025.py` (writes the
GWAS table), then
`Rscript plot_ptpn2_gwas_eqtl_locus.R 12650000 13050000 NA bar`.
The marginal association table `output/locus_ptpn2_marginal.tsv` is an input.
