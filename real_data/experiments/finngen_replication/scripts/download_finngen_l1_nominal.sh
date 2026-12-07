#!/bin/bash
# Download FinnGen multiome v1 level 1 cis-nominal eQTL summary statistics
# (six cell types matched to OneK1K plus the PBMC pseudobulk) and check each
# file against the MD5 in the release manifest.
# Usage: bash download_finngen_l1_nominal.sh <output_dir>
set -euo pipefail
OUT=${1:?output directory}
BASE=https://storage.googleapis.com/finngen-public-data-multiome
mkdir -p "$OUT"
curl -sSf -o "$OUT/finngen_multiome_v1.manifest.tsv" "$BASE/finngen_multiome_v1.manifest.tsv"
curl -sSf -o "$OUT/README.md" "$BASE/README.md"
: > "$OUT/md5.expected"
for CT in B CD4_T CD8_T DC Mono NK PBMC; do
  for EXT in tsv.gz tsv.gz.tbi; do
    F=finngen_multiome_v1.eQTL.l1.$CT.cis_nominal.$EXT
    curl -sSf --retry 5 -C - -o "$OUT/$F" "$BASE/eQTL/cis_nominal/$F"
    awk -F'\t' -v p="eQTL/cis_nominal/$F" -v f="$F" '$1==p {print $9"  "f}' \
      "$OUT/finngen_multiome_v1.manifest.tsv" >> "$OUT/md5.expected"
    echo "done $F"
  done
done
cd "$OUT" && md5sum -c md5.expected
