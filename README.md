# scfm_analysis

Companion analysis repository for the **scFM** (single-cell Fine Mapping) method
paper. This repo hosts the simulation and real-data pipelines used to evaluate
scFM against per-cell-type SuSiE, CAFEH, mvSuSiE, and CASE.

## Repo map

```
sim/                     Simulation pipelines (per-experiment subdirs)
real_data/               OneK1K real-data pipeline
figures/                 Final figures
results/                 Aggregated TSVs per analysis
```

Script headers cite files under `docs/` (for example `docs/MASTER.md`). These
are internal design notes and are not part of this repository.

## Reproducing the figures

The scripts and run order for each main figure are in
[`figures/main/README.md`](figures/main/README.md); those for the supplementary
figures are in [`figures/supp/README.md`](figures/supp/README.md).
