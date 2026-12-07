# FinnGen multiome summary statistics (v1)

Summary-level results from single-nucleus 10x multiome (snRNA-Seq + snATAC-Seq) of 1,108 samples, collected at the Finnish Blood Service and sequenced at the Klarman Cell Observatory, Broad Institute of MIT and Harvard.

Methods are described in the flagship paper ([Kanai, M. et al.](https://doi.org/10.1101/2025.11.25.25340489)). All coordinates are on GRCh38.

## Data access

These summary statistics are public. FinnGen asks that users complete the access form at <https://www.finngen.fi/en/access_results>.

Individual-level data, including single-cell count matrices, are not distributable under the national and European regulations (GDPR) governing FinnGen, and are available to approved researchers through the same procedure. Academic users wishing to work with the FinnGen project resource directly can follow the procedures at <https://www.finngen.fi/en/how-we-collaborate>.

## Release files

```
gs://finngen-public-data-multiome/
  eQTL/{cis,cis_nominal,finemapping}/
  caQTL/{cis,cis_nominal,finemapping}/
  peak_gene_links/
  peak_gene_links/nominal/
  cascade/
  coloc/
  atac_peaks/
  README.md
  finngen_multiome_v1.manifest.tsv
```

Every file is named `finngen_multiome_v1.{PRODUCT}[.{LEVEL}.{CELL_TYPE}][.{CHR}].{ANALYSIS}.{EXT}`.

Filenames use the short cell-type form, `{LEVEL}.{CELL_TYPE}`, for example `l1.CD4_T`. The `cell_type` column inside the files, and the cell-type labels in the manuscript's supplementary tables, use the long form `predicted.celltype.{LEVEL}.{CELL_TYPE}`, for example `predicted.celltype.l1.CD4_T`.

`finngen_multiome_v1.manifest.tsv` lists every released object with its parsed fields, size in bytes, and MD5.

## Cell types

Cell types were predicted from gene expression using the reference PBMC dataset from [Hao et al. (2020)](http://dx.doi.org/10.1016/j.cell.2021.04.048). `{LEVEL}` is `l1` or `l2`. QTL results cover 33 cell types.

- `l1` (9): `B`, `CD4_T`, `CD8_T`, `DC`, `Mono`, `NK`, `PBMC`, `other`, `other_T`
- `l2` (24): `B_intermediate`, `B_memory`, `B_naive`, `CD14_Mono`, `CD16_Mono`, `CD4_CTL`, `CD4_Naive`, `CD4_TCM`, `CD4_TEM`, `CD8_Naive`, `CD8_TEM`, `HSPC`, `ILC`, `MAIT`, `NK`, `NK_CD56bright`, `NK_Proliferating`, `Plasmablast`, `Platelet`, `Treg`, `cDC2`, `dnT`, `gdT`, `pDC`

`PBMC` at level 1 is the pseudobulk across all cells rather than a cell type. Accessibility tracks are level 2 only and cover 27 cell types, adding `CD4_Proliferating`, `CD8_TCM`, and `cDC1`, which have tracks but too few cells for QTL mapping.

## eQTL

`eQTL/cis/finngen_multiome_v1.eQTL.{LEVEL}.{CELL_TYPE}.cis_acat.tsv.gz`

Gene-level results from SAIGE-QTL, with cis-eGenes declared at `ACAT_q` < 0.05.

| Column | Description |
|---|---|
| `phenotype_id` | Ensembl gene ID |
| `cell_type` | Cell type label |
| `ACAT_p` | Gene-level P value, an unweighted Cauchy combination (ACAT) of the nominal P values across cis variants |
| `top_pval` | Smallest nominal P value in the cis window |
| `top_MarkerID` | Variant with the smallest nominal P value, as `{CHR}_{POS}_{REF}_{ALT}` |
| `ACAT_q` | Storey q-value for `ACAT_p` |

`eQTL/cis_nominal/finngen_multiome_v1.eQTL.{LEVEL}.{CELL_TYPE}.cis_nominal.tsv.gz` (+ `.tbi`)

Every tested variant-gene pair, tabix-indexed. Variants within 1 Mb of the TSS with minor allele count > 20.

| Column | Description |
|---|---|
| `#CHR`, `POS` | Variant chromosome and position |
| `cell_type` | Cell type label |
| `phenotype_id` | Ensembl gene ID |
| `MarkerID` | Variant ID, `{CHR}_{POS}_{REF}_{ALT}` |
| `AF_Allele2` | Frequency of allele 2, the alternate and effect allele |
| `BETA`, `SE` | Effect size and standard error, oriented to allele 2 |
| `p.value` | Nominal P value |

## caQTL

`caQTL/cis/finngen_multiome_v1.caQTL.{LEVEL}.{CELL_TYPE}.cis_acat.tsv.gz`

Peak-level results from tensorQTL, with caPeaks declared at `qval` < 0.05. The cell type is given by the filename rather than a column.

| Column | Description |
|---|---|
| `phenotype_id` | Peak ID, `chr-start-end` with a 1-based start |
| `pval_acat` | Peak-level P value, an unweighted Cauchy combination (ACAT) of the nominal P values across cis variants |
| `pval_nominal` | Smallest nominal P value in the cis window |
| `variant_id` | Variant with the smallest nominal P value, as `{CHR}_{POS}_{REF}_{ALT}` |
| `qval` | Storey q-value for `pval_acat` |

`caQTL/cis_nominal/finngen_multiome_v1.caQTL.{LEVEL}.{CELL_TYPE}.cis_nominal.tsv.gz` (+ `.tbi`)

Every tested variant-peak pair, tabix-indexed. Variants within 100 kb of the peak center.

Accessibility was summed per peak, divided by peak length in kilobases, log2-CP10K normalized, then inverse-rank normalized, so `slope` is in standard-deviation units of that transformed phenotype. eQTL effect sizes come from the SAIGE-QTL Poisson mixed model on single-cell counts, so magnitudes are not comparable between the two modalities.

| Column | Description |
|---|---|
| `#chrom`, `position` | Variant chromosome and position |
| `cell_type` | Cell type label |
| `phenotype_id` | Peak ID |
| `variant_id` | Variant ID, `{CHR}_{POS}_{REF}_{ALT}` |
| `start_distance`, `end_distance` | Signed distance from the variant to the peak start and end |
| `af` | Frequency of the alternate and effect allele |
| `ma_samples` | Number of samples carrying the minor allele |
| `ma_count` | Minor allele count |
| `pval_nominal` | Nominal P value |
| `slope`, `slope_se` | Effect size and standard error, per alternate-allele dosage |

## Fine-mapping

`{eQTL,caQTL}/finemapping/finngen_multiome_v1.{eQTL,caQTL}.{LEVEL}.{CELL_TYPE}.{CHR}.SUSIE.{snp,cred,cred_99}.tsv.gz`

SuSiE fine-mapping with covariate-adjusted in-sample LD, run for each eGene or caPeak significant at FDR < 0.05, so these files do not cover every tested feature. `{CHR}` is `chr1` to `chr22` or `chrX`. Up to 10 credible sets per region. `.snp` files are tabix-indexed. A file is written for every cell type and chromosome regardless, so 87 combinations with no credible sets have empty files.

`.snp` files, per-variant results:

| Column | Description |
|---|---|
| `trait` | Internal pipeline dataset name, which encodes the modality and cell type rather than the fine-mapped feature |
| `region` | The fine-mapped feature and its window, for example `chr21-36966496-36966995` |
| `v` | Variant ID, colon-delimited and without a `chr` prefix |
| `rsid` | Variant ID as `{CHR}_{POS}_{REF}_{ALT}`, not an rs number |
| `chromosome`, `position` | Variant position |
| `allele1`, `allele2` | Reference and alternate alleles. `allele2` is the effect allele |
| `maf` | Minor allele frequency |
| `beta`, `se`, `p` | Marginal association statistics, oriented to `allele2` |
| `mean`, `sd` | Posterior mean and standard deviation of the effect size, oriented to `allele2` |
| `prob` | Posterior inclusion probability (PIP) |
| `cs` | Index of the 95% credible set containing the variant, or -1 |
| `cs_specific_prob` | PIP within that credible set |
| `low_purity` | Whether the credible set failed the purity filter |
| `lead_r2` | r^2 with the lead variant of the credible set |
| `*_99` | The same quantities for 99% credible sets |
| `alpha1`-`alpha10` | Per-component posterior inclusion probabilities |
| `mean1`-`mean10`, `sd1`-`sd10` | Per-component posterior effect size and standard deviation |
| `lbf_variable1`-`lbf_variable10` | Per-component log Bayes factors |

`.cred` and `.cred_99` files, one row per 95% or 99% credible set:

| Column | Description |
|---|---|
| `trait` | Internal pipeline dataset name, as above |
| `region` | The fine-mapped feature and its window |
| `cs` | Credible set index |
| `cs_log10bf` | log10 Bayes factor for the credible set |
| `cs_avg_r2`, `cs_min_r2` | Mean and minimum pairwise r^2 among its variants |
| `low_purity` | Whether the credible set failed the purity filter |
| `cs_size` | Number of variants in the credible set |

## Peak-gene links

`peak_gene_links/finngen_multiome_v1.peak_gene_links.{LEVEL}.{CELL_TYPE}.tsv.gz`
`peak_gene_links/nominal/finngen_multiome_v1.peak_gene_links.{LEVEL}.{CELL_TYPE}.nominal.tsv.gz`

Hurdle-model associations between gene expression and the accessibility of consensus peaks within 1 Mb of the TSS, computed with [fasthurdle](https://github.com/mkanai/fasthurdle). Significance is from a joint chi-squared score test with stage-wise confirmation, screening on Benjamini-Hochberg FDR < 0.05 and confirming each component by the Holm procedure.

Two tiers are released. `peak_gene_links/` is the manuscript's analysis set, which additionally requires at least 5,000 expressing cells, and carries the significance and regulatory-mode calls in columns 19 to 28. `peak_gene_links/nominal/` covers every candidate pair without that filter and carries columns 1 to 18 only, so it has no significance calls. Multiple-testing correction was applied over the analysis set, so recomputing it over the nominal files would not reproduce the manuscript.

In `l2.HSPC`, `l2.ILC`, `l2.NK_Proliferating`, and `l2.Plasmablast`, no gene reaches 5,000 expressing nuclei, so their analysis-set files contain a header only. Their nominal files are populated.

| Column | Description |
|---|---|
| `peak_id` | Peak ID, `chr-start-end` with a 1-based start |
| `gene_id` | Ensembl gene ID |
| `total_cell_num` | Number of cells used |
| `expr_cell_num` | Cells with non-zero expression of the gene |
| `open_cell_num` | Cells with non-zero accessibility at the peak |
| `sd_gene_expr`, `sd_gene_expr_nonzero` | Standard deviation of gene expression, over all cells and over expressing cells |
| `sd_peak_acc`, `sd_peak_acc_expr` | Standard deviation of peak accessibility, over all cells and over expressing cells |
| `hurdle_zero_beta`, `hurdle_zero_se` | Effect size (log-odds) and standard error from the zero-inflation component, testing whether accessibility predicts the probability of expression |
| `hurdle_zero_nlog10p` | -log10 P value for the zero-inflation component |
| `hurdle_zero_spa` | Whether the saddlepoint approximation was applied. `FALSE` throughout |
| `hurdle_count_beta`, `hurdle_count_se` | Effect size and standard error from the count component, in change of log expression counts per unit increase in accessibility counts |
| `hurdle_count_nlog10p` | -log10 P value for the count component |
| `hurdle_count_spa` | Whether the saddlepoint approximation was applied. `FALSE` throughout |
| `cell_type` | Cell type label |
| `chisq_joint` | Joint 2-degree-of-freedom score statistic |
| `p_joint` | Screening P value from chi-squared(2) on `chisq_joint` |
| `q_joint` | Benjamini-Hochberg adjusted `p_joint` |
| `selected` | Whether the pair passed screening at `q_joint` < 0.05 |
| `p_adj_zero`, `p_adj_count` | Holm-adjusted component P values, computed only within selected pairs and `NA` otherwise |
| `sig_zero`, `sig_count` | Whether each component is confirmed at adjusted P < 0.05 |
| `mode` | Regulatory mode: `switch` (zero-inflation only), `rheostat` (count only), `dual` (both), `omnibus_only` (neither confirmed), or `not_significant` |
| `sig` | Whether the link is significant, equivalent to `mode` not being `not_significant` |

## CASCADE

`cascade/finngen_multiome_v1.cascade.{gene,peak,variant}.tsv.gz`
`cascade/finngen_multiome_v1.cascade.variant.{LEVEL}.{CELL_TYPE}.tsv.gz`

CASCADE classifies eGenes and caPeaks by cell-type specificity and fine-mapped variants (PIP > 0.5) by regulatory mechanism.

Gene and peak tables:

| Column | Description |
|---|---|
| `gene_id` / `peak_id` | Feature identifier |
| `cell_type_specificity` | Specificity category, from cross-lineage shared to single cell-type |
| `cell_type_specificity_pattern` | Underlying pattern the category was collapsed from |
| `significant_cts`, `tested_cts` | Cell types where the feature is significant, and where it was tested |
| `n_significant_cts`, `n_tested_cts` | Counts of the above |
| `n_cs_clusters` | Number of merged credible-set clusters |
| `top_variant` | Lead variant across cell types |
| `max_chisq` | Largest chi-squared statistic across cell types |
| `variant_heterogeneity_pattern`, `variant_heterogeneity` | Whether effects shared across cell types arise from the same or distinct causal variants |

Variant table:

| Column | Description |
|---|---|
| `variant_id` | Variant ID, `{CHR}_{POS}_{REF}_{ALT}` |
| `qtl_mechanism_category` | Mechanistic category, from Local Cascade through Only eQTL |
| `qtl_pattern_number`, `qtl_pattern` | The mutually exclusive pattern the category was collapsed from |
| `cell_type_specificity` | Specificity category for the variant |
| `gene_cell_type_specificity`, `peak_cell_type_specificity` | Specificity of the associated gene and peak |
| `best_cell_types`, `significant_cts` | Cell types driving the assignment, and where the variant is significant |
| `gene_affected_cell_types`, `peak_affected_cell_types` | Cell types with an eQTL or caQTL effect |
| `associated_genes`, `associated_peaks` | Features associated with the variant |
| `cascade_peak_genes` | Genes reached through a peak-gene link |
| `peak_overlap` | `TRUE` or `FALSE`, whether the variant lies in a consensus peak |
| `caqtl` | `No detected caQTL`, `For overlapping peak`, or `For non-overlapping peak` |
| `peak_gene_link` | `No link`, `For caQTL peak`, or `For overlapping peak` |
| `eqtl` | `No detected eQTL`, `eQTL`, `For linked gene`, or `For non-linked gene` |
| `link_mechanism` | Regulatory mode of the supporting peak-gene link, `NA` where there is none |

The per-cell-type variant tables carry `variant_id`, `qtl_pattern_number`, `qtl_mechanism_category`, `associated_genes`, `associated_peaks`, `cascade_peak_genes`, `peak_overlap`, `caqtl`, `peak_gene_link`, `eqtl`, and `link_mechanism`, giving the mechanism assigned within that cell type before aggregation.

## Colocalization

`coloc/finngen_multiome_v1.coloc.FinnGen_{R12,KANTA}.{eQTL,caQTL}.tsv.gz`

Colocalization between molQTL credible sets and FinnGen R12 endpoints or KANTA laboratory measurements, using [coloc.susie.direct](https://github.com/FINNGEN/coloc.susie.direct) with default priors.

These files retain all colocalizations with `PP.H4.abf` >= 0.5 and are broader than the manuscript's analysis set. To reproduce the manuscript, apply `PP.H4.abf` > 0.8, `cs1_log10bf` and `cs2_log10bf` > 0.9, `probmass_1` and `probmass_2` > 0.5, and `cs_overlap` > 0.

| Column | Description |
|---|---|
| `dataset1`, `dataset2` | Source datasets. The cell type and level are parsed from `dataset2` |
| `trait1` | GWAS trait. A FinnGen endpoint code for R12, or a numeric OMOP laboratory code for KANTA, decodable at <https://labvalues.finngen.fi/> |
| `trait2` | Molecular feature, an Ensembl gene ID or a peak ID |
| `region1`, `region2` | Fine-mapped regions |
| `cs1`, `cs2` | Credible set indices |
| `nsnps`, `nsnps1`, `nsnps2` | Variants in the overlap, and in each dataset's region |
| `hit1`, `hit2` | Lead variant of each credible set, as `{CHR}_{POS}_{REF}_{ALT}` |
| `hit1_info`, `hit2_info` | Effect size and P value for each lead variant, comma-delimited as `beta,p` |
| `PP.H0.abf`-`PP.H4.abf` | Posterior probabilities of the five coloc hypotheses |
| `low_purity1`, `low_purity2` | Whether either credible set failed the purity filter |
| `cs1_log10bf`, `cs2_log10bf` | log10 Bayes factor for each credible set |
| `cs1_size`, `cs2_size` | Number of variants in each credible set |
| `clpp`, `clpa` | Colocalization posterior probability and abundance across the credible-set pair. `NA` where the credible sets do not overlap |
| `cs_overlap` | Number of variants shared between the credible sets |
| `topInOverlap` | Two comma-delimited indicators, for dataset 1 and dataset 2, of whether each lead variant lies in the overlap |
| `probmass_1`, `probmass_2` | Probability mass of each credible set in the overlapping region |
| `colocRes` | Source result identifier |

## ATAC peaks and tracks

`atac_peaks/finngen_multiome_v1.consensus_peaks.bed.gz`

Consensus peaks across level-2 cell types, called with MACS2 and merged with ArchR's iterative overlap procedure. Six columns, 0-based half-open per BED convention: chromosome, start, end, the name of the contributing cell-type peak, its read count, and strand. Because overlapping elements were merged, not all peaks span the same width.

The `peak_id` used elsewhere in this release is the same interval written 1-based, so `chr1 816085 816585` is `peak_id` `chr1-816086-816585`.

The file holds 298,224 consensus peaks. Of these, 297,024 carry through to the QTL analyses; the remainder, including all peaks on chrY, were dropped by the feature-level detection filters.

`atac_peaks/finngen_multiome_v1.atac.l2.{CELL_TYPE}.bw`
`atac_peaks/finngen_multiome_v1.atac.l2.{CELL_TYPE}.normalized.bw`

Pseudobulk chromatin accessibility tracks. Normalized tracks are scaled to counts per one million fragments. Raw tracks are not comparable across cell types.

## Code availability

- [FINNGEN/singlecell-pipeline](https://github.com/FINNGEN/singlecell-pipeline), single-cell processing and QTL mapping workflows
- [FINNGEN/finemapping-pipeline](https://github.com/FINNGEN/finemapping-pipeline), fine-mapping
- [FINNGEN/coloc.susie.direct](https://github.com/FINNGEN/coloc.susie.direct), colocalization
- [mkanai/cascade](https://github.com/mkanai/cascade), the CASCADE framework
- [mkanai/fasthurdle](https://github.com/mkanai/fasthurdle), hurdle models for the peak-gene links
- [mkanai/ldcov](https://github.com/mkanai/ldcov), covariate-adjusted LD for fine-mapping

## Citation

Kanai, M. et al. [Population-scale immune multiome atlas reveals regulatory disease mechanisms](https://doi.org/10.1101/2025.11.25.25340489). medRxiv (2025)

## Contact

Lead analyst: Masahiro Kanai (<mkanai@broadinstitute.org>)

PIs: Ramnik Xavier (<rxavier@broadinstitute.org>), Mark Daly (<mjdaly@broadinstitute.org>)
