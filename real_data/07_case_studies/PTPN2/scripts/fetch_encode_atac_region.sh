#!/bin/bash
# Fetch ENCODE ATAC-seq "fold change over control" bigWigs (GRCh38) for matched
# resting and stimulated primary immune cells, keep only the PTPN2 region, and
# delete the bigWig again. Each bigWig goes to /scratch1 while it is read; only
# the small per-track region tables stay in the project.
#
# Region kept: chr18:12,500,001-13,200,001 (GRCh38). In this region GRCh38
# coordinates are GRCh37 + 1 (checked on rs559406, rs1893217, rs2542151), so the
# tables carry a start_b37 / end_b37 column = GRCh38 - 1.
#
# Pairs are donor-matched (same donor age and sex in ENCODE):
#   CD4 T    resting ENCSR841LHT, anti-CD3/CD28 36 h ENCSR991PBP
#   CD8 T    resting ENCSR476VJY, anti-CD3/CD28 36 h ENCSR718HWW
#   NK       resting ENCSR305QTE, IL-12 + IL-15 + IL-18 72 h ENCSR854TTM (pooled replicates)
#   naive B  resting ENCSR903WVU, anti-CD40 + anti-IgM 72 h (and further factors) ENCSR379NMT (pooled)
#
# Output: PTPN2/data/encode_atac/<label>.tsv and manifest.tsv
set -euo pipefail

OUT=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/07_case_studies/PTPN2/data/encode_atac
TMP=/scratch1/$USER/tmp/encode_atac
RSCRIPT=/apps/spack/2406/apps/linux-rocky8-x86_64_v3/gcc-13.3.0/r-4.4.2-6fk42no/bin/Rscript
mkdir -p "$OUT" "$TMP"
export OPENBLAS_NUM_THREADS=1

# label  cell_type  state  experiment  file
TRACKS="
CD4T_resting      T4   resting     ENCSR841LHT ENCFF681VRR
CD4T_stimulated   T4   stimulated  ENCSR991PBP ENCFF858UDC
CD8T_resting      T8   resting     ENCSR476VJY ENCFF308HXP
CD8T_stimulated   T8   stimulated  ENCSR718HWW ENCFF568OPL
NK_resting        NK   resting     ENCSR305QTE ENCFF194EMK
NK_stimulated     NK   stimulated  ENCSR854TTM ENCFF971FBW
NaiveB_resting    BIN  resting     ENCSR903WVU ENCFF527HBZ
NaiveB_stimulated BIN  stimulated  ENCSR379NMT ENCFF934HGD
"

printf 'label\tcell_type\tstate\texperiment\tfile\tassembly\toutput_type\tmd5_bigwig\n' > "$OUT/manifest.tsv"
echo "$TRACKS" | while read -r label ct state exp acc; do
  [ -z "$label" ] && continue
  bw="$TMP/$acc.bigWig"
  echo "[$(date +%T)] $label: downloading $acc"
  curl -sSL --retry 3 -m 3000 -o "$bw" "https://www.encodeproject.org/files/$acc/@@download/$acc.bigWig"
  md5=$(md5sum "$bw" | cut -d' ' -f1)
  "$RSCRIPT" -e '
    suppressPackageStartupMessages({library(rtracklayer); library(GenomicRanges)})
    a <- commandArgs(trailingOnly = TRUE)
    x <- import.bw(a[1], which = GRanges("chr18", IRanges(12500001, 13200001)))
    d <- data.frame(chrom = "chr18", start_b38 = start(x), end_b38 = end(x),
                    start_b37 = start(x) - 1L, end_b37 = end(x) - 1L, score = x$score)
    write.table(d, a[2], sep = "\t", quote = FALSE, row.names = FALSE)
    cat(sprintf("  %d intervals, max %.1f, mean %.2f\n", nrow(d), max(d$score),
                weighted.mean(d$score, d$end_b38 - d$start_b38 + 1)))
  ' "$bw" "$OUT/$label.tsv" 2>&1 | grep -v "OpenBLAS\|built under\|Warning message" || true
  printf '%s\t%s\t%s\t%s\t%s\tGRCh38\tfold change over control\t%s\n' \
    "$label" "$ct" "$state" "$exp" "$acc" "$md5" >> "$OUT/manifest.tsv"
  rm -f "$bw"
done
rmdir "$TMP" 2>/dev/null || true
echo "[$(date +%T)] done"
ls -la "$OUT"
