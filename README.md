# scfm_analysis

Companion analysis repository for the **scFM** (single-cell Fine Mapping) method
paper. This repo hosts the simulation and real-data pipelines used to evaluate
scFM against per-cell-type SuSiE, CAFEH, and mvSuSiE.

This repository is a clean rebuild — all analyses are being **rerun** under a
revised scFM configuration that calls `finemap(..., check_null_threshold = 0)`.
See `docs/MASTER.md` for context, the rerun dashboard, and links to per-analysis
design docs.

## Repo map

```
docs/                    Design docs (see MASTER.md first)
sim/                     Simulation pipelines (per-experiment subdirs)
real_data/               OneK1K real-data pipeline
figures/                 Final, human-verified figures only
results/                 Aggregated TSVs per analysis
```

## Quick start

1. Read `docs/MASTER.md` — explains the eGene-discovery gap, the `check_null`
   fix, and indexes every sub-pipeline.
2. Pick a sub-doc (`docs/sim_*.md`, `docs/real_data.md`) for the analysis you
   want to rerun.
3. Each sub-doc lists its scripts, SLURM submission commands, aggregation
   steps, and current rerun status.
