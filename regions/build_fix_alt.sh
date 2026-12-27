#!/usr/bin/env bash
set -euo pipefail

OUT_DIR=${1:?Usage: build_fix_alt.sh <outdir>}
BASE=https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database
mkdir -p "$OUT_DIR"
for table in altLocations fixLocations; do
    curl -fsSL "$BASE/$table.txt.gz" -o "$OUT_DIR/$table.txt.gz"
done

{
    printf '# UCSC hg38 altLocations + fixLocations; downloaded %s UTC\n' "$(date -u +%F)"
    gzip -dc "$OUT_DIR/altLocations.txt.gz" "$OUT_DIR/fixLocations.txt.gz" \
        | cut -f2-5 | LC_ALL=C sort -k1,1 -k2,2n -k3,3n
} | gzip -n > "$OUT_DIR/hg38.fix_alt.bed.gz"
