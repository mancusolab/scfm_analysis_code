# FinnGen replication of OneK1K fine-mapping: plan

Status: started 2026-11-30. Follow-up analysis after the case study. The
replication counts per cell type are main Figure 4 F since 2026-12-03.

## Question

1. Do the credible sets found in OneK1K replicate in an independent cohort,
   and does the replication rate differ between SuSiE, mvSuSiE, CASE and scFM?
2. Are scFM's cell type calls right? A credible set should replicate more
   often in the cell types scFM calls active than in those it calls inactive.

## Replication data

FinnGen multiome v1 (Kanai et al., medRxiv 10.1101/2025.11.25.25340489):
single-nucleus multiome of PBMCs from 1,108 Finnish donors, cis-eQTLs by
SAIGE-QTL (Poisson mixed model on single-cell counts), GRCh38. Public summary
statistics at `gs://finngen-public-data-multiome/`. FinnGen asks users to fill
in the form at <https://www.finngen.fi/en/access_results>.

Downloaded (level 1, six cell types matched to OneK1K plus the PBMC
pseudobulk; MD5 checked against the release manifest):

- `data/finngen_l1_nominal/`: every tested variant-gene pair, tabix-indexed,
  16 GB. Columns `#CHR POS cell_type phenotype_id MarkerID AF_Allele2 BETA SE
  p.value`. Variants within 1 Mb of the TSS with minor allele count > 20.
  `MarkerID` is `chr_pos_REF_ALT`; the effect allele is ALT.
- `data/finngen_l1_cis/`: gene-level results (`ACAT_p`, `ACAT_q`), one row per
  tested gene. Used to tell "gene not tested in FinnGen" from "SNP missing".

Not downloaded: level 1 `other` and `other_T` (no OneK1K counterpart), level 2
(24 finer cell types), FinnGen's own SuSiE fine-mapping.

Script: `scripts/download_finngen_l1_nominal.sh`.

## Cell type map

| OneK1K | FinnGen level 1 |
|---|---|
| T4 | CD4_T |
| T8 | CD8_T |
| NK | NK |
| BMem, BIN | B |
| MonoC, MonoNC | Mono |
| DC | DC |
| Plasma | none |

Level 1 cannot separate BMem from BIN or MonoC from MonoNC, and has no plasma
cells. Level 2 has B_naive, B_memory, CD14_Mono, CD16_Mono and Plasmablast, at
lower power per cell type.

## OneK1K inputs

Genes: the 9,637 genes of `01_run_methods/output/unified_genes_scfm.txt`.

| Method | Credible sets | Cell type call |
|---|---|---|
| scFM | `01_run_methods/output/scfm_unified/<gene>.check_null.cs.tsv` | `<gene>.active_cell_types.tsv` (`p_i >= 1/(2k)`) |
| SuSiE | `01_run_methods/output/susie_unified/<gene>.susie.res.cs.celltype<j>.tsv` | the cell type of the fit |
| mvSuSiE | `scfm_analysis/real_data/genotype/<gene>/<gene>.mvsusie.cslfsr.res.cs.pip.tsv` | `<gene>.mvsusie.cslfsr.res.cs_lfsr.tsv`, lfsr <= 0.01 |
| CASE | `01_run_methods/output/case/<gene>.case.cs_ct.tsv` | the cell type of the set; `signal` merges sets across cell types |

SNP positions and alleles: the per-gene plink `.bim` in
`scfm_analysis/real_data/genotype/<gene>/` (b37). All four SNP indices are
0-based row positions in that file. The genotype dosage counts the first
allele of the SNP ID (column 6 of the `.bim`); this is the counted allele.

## Step 1. Download

Done 2026-11-30.

## Step 2. Harmonisation

1. Collect every credible set SNP of the four methods into one table
   (`scripts/collect_cs_snps.py`). The lead SNP of a set is the one with the
   largest weight (scFM `alpha`, SuSiE `alpha`, mvSuSiE and CASE PIP).
2. Lift the unique SNPs from b37 to GRCh38 with UCSC liftOver
   (`/project2/gazal_569/DATA/S2G/ENCODE4/ENCODE_agnostic/liftOver`, chain
   `/project2/gazal_569/DATA/ldsc/reference_files/bed_hg38/hg19ToHg38.over.chain.gz`).
   SNPs that do not map or that change chromosome are dropped. For a SNP that
   lands on the minus strand the alleles are reverse-complemented.
3. Match to FinnGen (`scripts/match_finngen.py`): same gene, same GRCh38
   position, same allele pair. FinnGen `BETA` and allele frequency are
   re-oriented to the counted allele. No strand-flip rescue: a position present
   with a different allele pair is not a match.

Launcher: `scripts/submit_harmonise.sh` (debug partition, one job).

Outputs in `output/harmonised/`:

| File | Content |
|---|---|
| `cs_snps.tsv` | one row per method, gene, credible set and SNP |
| `snp_lift.tsv` | b37 and GRCh38 position and lift status per SNP |
| `finngen_matched.tsv` | FinnGen statistics per gene, SNP and FinnGen cell type, oriented to the counted allele |
| `cs_match.tsv` | per credible set and FinnGen cell type: gene tested, lead SNP matched, number of SNPs matched, best matched SNP and its p-value |
| `match_summary.tsv` | the same counts per method and FinnGen cell type |

Known gap: FinnGen only tests variants with minor allele count > 20, and
Finnish allele frequencies differ from OneK1K's. The lead SNP of the PTPN2
credible set (`chr18_12857002_G_T_b37`, GRCh38 position 12857003) is absent
from the FinnGen files although PTPN2 is tested. The matched fraction is
therefore a result in its own right and is reported per method.

## Step 3. Signal replication per method

Unit: credible set (SuSiE and CASE: per merged signal, to be fixed before
scoring so that one signal found in several cell types counts once).

For each credible set and FinnGen cell type, two versions:

- lead SNP only;
- best matched SNP in the set, with the p-value Bonferroni-corrected for the
  number of matched SNPs in the set.

Measures: share of sets with p < 0.05 and the same effect direction, and
Storey's π1 of the p-values. Reference cell type for the method comparison:
PBMC (highest power), then each matched cell type. Sets are restricted to
genes FinnGen tested in that cell type.

Effect direction in OneK1K: the per-cell-type marginal effect at the SNP from
`geno.resid.tsv` and `pheno.resid.m.tsv` (same inputs as the fits). FinnGen
effects are on the Poisson scale, so only sign and p-value are compared.

Comparisons: all sets per method; sets found by scFM only; sets by scFM
sharing class (CTS, partial, shared).

## Step 4. Cell type replication

For each FinnGen cell type, split the scFM credible sets into those called
active in the mapped OneK1K cell type and those called inactive (cell types
not tested for the gene are left out). Compare the replication rate and π1
between the two groups. The comparison is within one FinnGen cell type, so
differences in power between cell types do not drive it.

For B and Mono, a set is active if it is active in either mapped OneK1K cell
type (BMem or BIN; MonoC or MonoNC).

Same split for mvSuSiE (lfsr <= 0.01), SuSiE (set found in that cell type) and
CASE (set found in that cell type).

## Replication per cell type: SuSiE, mvSuSiE, scFM (run 2026-12-02)

Scripts: `scripts/replication_per_celltype.py --method SuSiE|mvSuSiE|scFM`,
`scripts/plot_replication_per_celltype.R` (one method),
`scripts/plot_replication_per_celltype_methods.R` (three methods), launcher
`scripts/submit_replication.sh`. Outputs in `output/replication/`, prefixed
`susie_`, `mvsusie_` or `scfm_`.

- Unit: a credible set in a OneK1K cell type tested for the gene. Sets with the
  same SNP set in a gene count once (scFM 3,781 of 3,808; mvSuSiE 4,374;
  SuSiE 7,929 per-cell-type sets).
- Active: scFM loading `p_i >= 1/(2k)`; mvSuSiE per-set lfsr <= 0.01. SuSiE is
  fitted per cell type, so a SuSiE set is scored only in the cell type it was
  found in and has no inactive group.
- Lead SNP: largest `alpha` (scFM, SuSiE) or PIP (mvSuSiE) in the set. No PIP
  cutoff.
- Replicated: lead SNP has FinnGen p < 0.05 in the mapped FinnGen cell type and
  the same direction as the OneK1K marginal effect in that cell type
  (`<m>_lead_marginal.tsv`, simple regression on the residualised inputs).
- Denominator: sets whose gene FinnGen tested in that cell type and whose lead
  SNP is in the FinnGen file.
- Scored for the sets called active in the cell type and, separately, for
  those called inactive (`<m>_replication_by_celltype.tsv`; one row per cell
  type in `<m>_replication_table.tsv`).
- Figure `<m>_replication_per_celltype.png`: active sets, one bar per cell
  type in the OneK1K cell type colours, 95% Wilson interval, dashed line at the
  chance rate 0.025.
- Figure `replication_per_celltype_methods.png`: the three methods side by
  side per cell type, in the method colours and chronological order of
  `sim/_style/method_palette.R`.
- Figure `replication_counts_per_celltype_methods.png`
  (`scripts/plot_replication_counts_per_celltype_methods.R`): the same sets as
  counts, one panel per cell type, each method's bar stacked into replicated
  (solid) and not replicated (light) with the count printed in each segment;
  y axis free per panel.
  Since 2026-12-03 this is panel F of main Figure 4
  (`real_data/06_method_comparison/scripts/plot_fig4.R` sources the script;
  `figures/main/4.methods_comparison.png`).

## Open decisions

- Level 2 files for the B and monocyte subtypes and plasmablasts: after the
  level 1 result.
- Fallback for unmatched lead SNPs beyond "best SNP in the set" (LD proxy
  would need a Finnish or European LD panel).
