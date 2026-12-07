# PTPN2 case study: rs559406, PTPN2 expression and psoriasis

Started 2026-11-22. Status: Open Targets check and step 1 (conditional
analysis and colocalisation against Dand 2025) done. Replication, functional
tracks and the indel check not started.

## Question

Is the fine-mapped PTPN2 eQTL variant rs559406 also the variant behind an
autoimmune GWAS signal? Same question as `../IRF7/experiment.md`, where the
answer was "probably not".

## Our fine-mapping (OneK1K, unified runs)

Gene: PTPN2, ENSG00000175354. SNP: `chr18_12857002_G_T_b37` (rs559406, PTPN2
intron; 18:12,857,003 on build 38).

| Method | Result for rs559406 |
|---|---|
| scFM | credible set of 1 SNP, PIP 0.999; active in T4, T8, NK, BMem, DC (5 of 9, "partial", dominant NK) |
| mvSuSiE | credible set of 1 SNP, PIP 0.985 |
| CAFEH | credible set of 1 SNP, PIP 0.995 |
| CASE | top SNP of its first set (PIP 0.72); cell-type sets in BMem and Plasma only |
| SuSiE per cell type | no credible set in any of the 9 cell types |

The marginal eQTL is modest in every cell type (rs559406: NK p = 1.8e-7,
T8 1.9e-5, T4 2.4e-3, BMem 0.028, DC 0.05), which is why per-cell-type SuSiE
finds nothing and the joint methods do.

## Open Targets (queried 2026-11-22)

**Psoriasis: rs559406 is the lead SNP.**

| GWAS | Accession | p | rs559406 in the credible set |
|---|---|---|---|
| Dand 2025 | GCST90472771 | 5e-16 | alone, 0.99 (PICS) |
| Stuart 2021 | GCST90019017 | 1e-9 | alone, 0.99 (SuSiE-inf, from summary statistics) |
| Tsoi 2017 | GCST004346 | 1e-10 | 0.95, set of 2 (PICS) |
| Verma 2024 (MVP), several definitions | GCST90476186 and others | about 1e-11 | 0.68 to 0.96, sets of 1 to 2 |
| UK Biobank WGS 2025 | GCST90473937 | 8e-10 | 0.93, set of 2 (PICS) |

Also the lead SNP for haemoglobin, haematocrit, lymphocyte count and
basophil fraction.

**Other autoimmune diseases: a separate signal.** Type 1 diabetes,
inflammatory bowel disease, Crohn's disease, celiac disease, rheumatoid
arthritis, atopic dermatitis and hypothyroidism map to the rs1893217 /
rs2542151 group, 50 to 80 kb away. r2 with rs559406 is 0.17 to 0.18 in
1000 Genomes Europeans (0.22 in our donors), and rs559406 is in none of
those credible sets. No lupus credible set seen at either signal.

**Public eQTL.** GTEx thyroid has a PTPN2 eQTL credible set containing
rs559406 (PIP 0.72) that colocalises with psoriasis (H4 about 1, CLPP about
0.7). The only immune-cell set containing it is IFN-gamma-stimulated
monocytes (Fairfax 2014), PIP 0.07.

## Step 1 result: Dand 2025 (2026-11-22)

GWAS: Dand et al. 2025 (PMID 40021644), GCST90472771, European, 36,466
cases / 458,078 controls, GRCh37. Slice
`data/dand2025_GCST90472771_chr18_12200k_13500k_b37.tsv` (6,047 variants;
1,683 matched to our SNPs on position and alleles, which is every SNP in
our set). Script `scripts/coloc_dand2025.py`; outputs in `output/`
(`dand2025_summary.txt` first).

**The GWAS and the eQTL fine-map to the same SNP.**

- rs559406 is the top matched SNP (p = 5.2e-16). GWAS 95% credible set
  under one causal variant: rs559406 alone, PIP 0.999.
- No matched SNP has r2 >= 0.8 with rs559406.
- CLPP between the scFM credible set and the GWAS: 0.997.
- Conditional on the IBD / type 1 diabetes lead rs1893217, rs559406 keeps
  p = 2.1e-9. Conditional on rs559406, rs1893217 drops to p = 0.015. So the
  psoriasis signal is rs559406, not the other autoimmune signal.
- After conditioning on rs559406 the strongest remaining matched SNP has
  p = 2.4e-5 (chr18:12,906,947, r2 0.09 with the lead).

**Colocalisation per cell type (coloc.abf model).**

| Cell type | scFM active | eQTL p at rs559406 | PP.H4 | PP.H1 (GWAS only) |
|---|---|---|---|---|
| NK | yes | 1.8e-7 | 0.996 | 0.000 |
| T8 | yes | 1.9e-5 | 0.992 | 0.007 |
| T4 | yes | 2.4e-3 | 0.629 | 0.338 |
| BMem | yes | 0.028 | 0.153 | 0.658 |
| DC | yes | 0.050 | 0.119 | 0.817 |
| Plasma | no | 0.080 | 0.075 | 0.741 |
| BIN | no | 0.12 | 0.063 | 0.834 |
| MonoC | no | 0.36 | 0.032 | 0.895 |
| MonoNC | no | 0.46 | 0.027 | 0.876 |

Where PP.H4 is low the weight goes to "GWAS signal only", not to "distinct
variants" (PP.H3 at most 0.19): the eQTL is too weak in those cell types
for a single-cell-type test. SNP-level posterior at rs559406 is 0.998 or
higher in every cell type.

**Direction.** The G allele (frequency 0.45) raises psoriasis risk and
raises PTPN2 expression in T4, T8, NK, BMem and DC.

**Joint eQTL model, rs559406 + rs1893217.** rs559406 stays significant in
T4, T8, NK and BMem; rs1893217 is not significant in any (p 0.06 to 0.51).

## Caveats

- **Indels at the top of the GWAS peak.** Three insertion/deletion variants
  have p-values similar to rs559406 (chr18:12,875,316 p = 2.5e-17;
  12,866,436 p = 1.6e-16; 12,872,047 p = 2.2e-15) on a smaller effective
  sample (86,029 against 103,614). They are not in our eQTL SNP set, so the
  GWAS PIP of 0.999 is among matched SNPs only, and their LD with rs559406
  is unknown here. Open Targets' summary-statistic fine-mapping of
  Stuart 2021 still gives rs559406 alone.
- The marginal eQTL is weak; the case rests on joint fine-mapping.
- NK has a slightly stronger marginal SNP elsewhere (chr18:12,923,822,
  -log10 p 7.1 against 6.7; r2 0.11 with rs559406).
- scFM calls BMem and DC active, but colocalisation gives no support there.
- LD from 740 OneK1K donors used as the GWAS reference; coloc.abf
  re-implemented in Python and not checked against the R package; legacy
  residualised inputs.

## Figures (`output/`)

Script `scripts/plot_ptpn2_gwas_eqtl_locus.R`, same layout as the IRF7
figure: psoriasis GWAS on top, nine marginal eQTL panels, gene track.
Diamond = rs559406.

- `ptpn2_gwas_eqtl_locuszoom.png` (full cis-window)
- `ptpn2_gwas_eqtl_locuszoom_zoom.png` (chr18:12.65 to 13.05 Mb)
- `ptpn2_gwas_eqtl_locuszoom_zoom_ld.png` (same, coloured by r2 with rs559406)

## H3K27ac at rs559406 (2026-11-22)

Script `scripts/plot_ptpn2_h3k27ac_tracks.R`; tracks T4, T8, NK, MonoC,
MonoNC, DC (no B-cell track). Outputs `output/ptpn2_h3k27ac_tracks.png`
(chr18:12.65 to 13.05 Mb), `output/ptpn2_h3k27ac_tracks_closeup.png`
(12.82 to 12.90 Mb), `output/ptpn2_h3k27ac_point_query.tsv`.

**rs559406 is not in an H3K27ac peak in any of the six cell types.** Signal
within 500 bp is 0.1 to 1.7 times the regional background (T8 highest at 1.7).

It lies in a flat stretch of PTPN2 intron between two peaks:

- about 12.839 to 12.841 Mb, 17 kb away: strong in NK, MonoC, MonoNC and DC,
  weak in T4 and T8;
- about 12.884 Mb, 27 kb away: strong in all six cell types. This is
  probably the PTPN2 promoter; the gene-start coordinate in our annotation
  table (12,929,642) has no signal, so that table's PTPN2 start looks too far
  out.

## DNase, H3K4me3 and ATAC at rs559406 (2026-11-22)

Scripts `scripts/query_tracks_ptpn2.R` (bigWigs) and
`scripts/query_calderon_atac_ptpn2.py` (Calderon 2019 ATAC atlas, resting
and stimulated). Outputs `output/ptpn2_chromatin_query.tsv` and
`output/ptpn2_calderon_atac.tsv`.

**Resting-cell bigWigs: nothing at the SNP.** Fold over background within
500 bp:

| Assay | rs559406 | Promoter peak (12,884,337) |
|---|---|---|
| DNase (T4, T8, NK, naive B, B, MonoC) | 0.1 to 0.6 | 32 to 71 |
| H3K4me3 (T4, T8, NK, B, MonoC) | 0.1 to 0.9 | 13 to 18 |
| H3K27ac (six cell types) | 0.1 to 1.7 | 8 to 29 |

No 200-bp bin within 5 kb of the SNP exceeds 3.8 times background in any
track.

**Calderon ATAC: a stimulation-responsive peak starts 22 bp from the SNP.**
Peak chr18:12,857,024-12,858,479 (1,455 bp); rs559406 is at 12,857,002, just
outside the called boundary.

| Cell type | Resting CPM | Stimulated CPM |
|---|---|---|
| CD4 T | 2.4 | 8.0 |
| CD8 T | 2.1 | 4.9 |
| naive B | 1.6 | 4.4 |
| B (other) | 2.5 | 2.9 |
| NK | 1.9 | 1.7 |
| monocyte | 0.9 | 1.6 |
| DC | 2.7 | no stimulated samples |

For scale, the promoter peak (chr18:12,884,422-12,886,961) is 7 to 24 CPM
resting and 8 to 15 stimulated. In stimulated CD4 T cells the peak next to
the SNP is as accessible as the promoter (8.0 against 8.1).

Reading: no active mark in resting cells, but an element beside the SNP
opens on stimulation in CD4 T, CD8 T and naive B cells. Caveats: the SNP is
22 bp outside the peak, and union-peak boundaries are approximate; NK, the
cell type with the strongest eQTL, does not respond; OneK1K cells are
unstimulated.

## ENCODE ATAC coverage tracks, resting and stimulated (2026-11-22)

The Calderon atlas is a peak-level count table, so it cannot show peak
shape. ENCODE ATAC-seq bigWigs (fold change over control, GRCh38) give real
coverage. Four donor-matched pairs:

| Cell type | Resting | Stimulated |
|---|---|---|
| CD4 T | ENCSR841LHT | ENCSR991PBP, anti-CD3/CD28 36 h |
| CD8 T | ENCSR476VJY | ENCSR718HWW, anti-CD3/CD28 36 h |
| NK | ENCSR305QTE | ENCSR854TTM, IL-12 + IL-15 + IL-18 72 h |
| naive B | ENCSR903WVU | ENCSR379NMT, anti-CD40 + anti-IgM 72 h (and further factors) |

`scripts/fetch_encode_atac_region.sh` downloads each bigWig to `/scratch1`,
keeps chr18:12.5-13.2 Mb as `data/encode_atac/<label>.tsv` and deletes the
bigWig; file accessions and md5 sums are in `data/encode_atac/manifest.tsv`.
GRCh38 = GRCh37 + 1 in this region (checked on three SNPs); the tables carry
both. `scripts/plot_ptpn2_atac_encode_tracks.R` draws
`output/ptpn2_atac_encode_tracks.png` (12.82-12.90 Mb) and
`output/ptpn2_atac_encode_tracks_closeup.png` (12.850-12.865 Mb), and writes
`output/ptpn2_atac_encode_point_query.tsv` and `ptpn2_atac_encode_summit.tsv`.

**A peak cluster next to rs559406 appears on stimulation in CD4 T, CD8 T and
naive B cells.** It spans about 12,857,200 to 12,858,600.

| Cell type | Summit signal, resting | Summit signal, stimulated | Summit minus SNP |
|---|---|---|---|
| CD4 T | 5.4 | 14.0 | +706 bp |
| CD8 T | 3.3 | 13.9 | +702 bp |
| naive B | 5.2 | 18.1 | +693 bp |
| NK | 2.7 | 3.5 | +707 bp |

In stimulated CD4 T, CD8 T and naive B cells the summit is as high as or
higher than half the promoter peak of the same track.

**rs559406 is at the foot of the cluster, not under a summit.** Signal at
the SNP base is 0.2 to 1.0 in every track, at background. The main summit is
about 700 bp away and the nearest sub-peak about 400 bp away. This agrees
with the Calderon atlas, where the called peak starts 22 bp from the SNP.

NK, the cell type with the strongest eQTL, shows almost no response. The
stimulation conditions differ between cell types and from the Calderon
atlas; one donor per track.

## Replication of the eQTL in other datasets (2026-11-22)

**eQTLGen phase I (Võsa et al. 2021; blood, 34 cohorts, 31,313 donors).**
Row looked up by the user in the phase I cis-eQTL file:
rs559406, PTPN2, p = 1.08e-14, Z = +7.73 for allele G (other allele T),
FDR 0. Same direction as ours. Z of 7.7 in 31,313 donors is about 0.2% of
expression variance; in our data the SNP explains about 4% in NK and 2.5% in
T8 with 740 donors. Not yet checked: whether rs559406 is the lead PTPN2
variant in eQTLGen.

**eQTL Catalogue release 8, blood and immune-cell gene-expression datasets.**
Marginal association of rs559406 (GRCh38 18:12,857,003) with PTPN2, read
from each dataset's `all.tsv.gz` by remote tabix (the web API is retired).
142 datasets selected, 131 returned a row; table
`output/ptpn2_rs559406_eqtl_catalogue.tsv` (beta is for allele T, so a
negative beta is our direction). The Catalogue's own OneK1K processing was
left out (same cohort). Files for INTERVAL (4,729 donors), DICE (8
datasets), MAGE and GAinS are listed in the metadata but absent from the
server.

- No dataset reaches p < 1e-5. 14 of 131 have p < 0.05.
- Same direction as ours in 76 of 131.
- Whole blood: GTEx v10 (800 donors) p = 0.85; Lepik 2017 (443) p = 1.2e-3,
  same direction; TwinsUK (195) p = 0.40. GTEx spleen p = 0.25.
- LCL: opposite direction in all 6 datasets (TwinsUK p = 5.3e-5,
  GEUVADIS 5.6e-4, CAP 3.2e-3).
- BLUEPRINT: neutrophil p = 1.4e-5 same direction; CD4 T p = 0.12 same
  direction; monocyte p = 0.63.
- Resting T-cell subsets across studies: same direction in 37 of 52, none
  below p = 0.015. All 8 resting Cytoimmgen CD4 T datasets are in our
  direction (p 0.085 to 0.47).
- Cytoimmgen CD4 T after anti-CD3/CD28: mixed direction; three 40 h subsets
  have p = 9e-4 to 0.011 in the opposite direction. 40 subsets tested, so
  this is suggestive only.
- NK: 4 datasets, 85 to 162 donors, p 0.29 to 0.94.

**GTEx v10 portal, significant single-tissue eQTLs at rs559406
(chr18_12857003_G_T_b38; queried 2026-11-22).** 23 rows, two genes. NES is
for allele T, negative everywhere, so G raises expression (our direction).

- PTPN2: 4 tissues. Oesophagus gastro-oesophageal junction p = 7.2e-7,
  thyroid 2.7e-6, tibial nerve 2.9e-6, liver 3.2e-6. Not significant in
  whole blood, spleen or LCL.
- LINC01882 (lncRNA next to PTPN2, 12,739,488-12,776,139 b37; RP11-973H7.1
  in GTEx v8): 19 tissues, stronger than PTPN2. Tibial artery p = 7.5e-14,
  aorta 1.9e-12, lung 4.7e-11, whole blood 3.0e-7.

In our data LINC01882 (ENSG00000260302) was tested and has a credible set,
but rs559406 has PIP below 1e-6 for it; the SNP's only credible set here is
for PTPN2. So bulk GTEx links this SNP mainly to LINC01882, and our immune
single-cell data link it to PTPN2.

Reading: the eQTL is real (eQTLGen) with a very small effect in bulk blood,
consistent with GTEx seeing nothing at 800 donors. The independent
single-cell and sorted-cell cohorts are too small (60 to 200 donors) to
confirm or refute the T and NK effect.

## Next steps

1. Indels: get their LD with rs559406 (1000 Genomes or OneK1K imputed
   genotypes) and their rsIDs; check whether Dand 2025's own fine-mapping
   reports rs559406.
2. Replicate in Stuart 2021 (GCST90019017, GRCh37 file available; European
   plus South Asian, so LD match is weaker).
3. H3K27ac and other tracks at rs559406 (`../IRF7/scripts/plot_irf7_h3k27ac_tracks.R`
   as the template).
4. Decide whether the comparison is "joint methods against per-cell-type
   SuSiE" (mvSuSiE and CAFEH also find this SNP).
