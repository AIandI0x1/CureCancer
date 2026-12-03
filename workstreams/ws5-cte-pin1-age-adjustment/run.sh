#!/usr/bin/env bash
# WS5: CTE PIN1 age-adjustment reanalysis.
# Reproduces results.json from pinned GEO supplementary files.
# Requires: python3, numpy. Nothing else.
set -euo pipefail

cd "$(dirname "$0")"

COUNTS_URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157330/suppl/GSE157330_all_htseq_counts_InterNERev.csv.gz"
MATRIX_URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157330/matrix/GSE157330_series_matrix.txt.gz"
COUNTS_SHA="809a7f8b6ee1ad124bfffa218a0d4bf1eef0ee920a37ed5461fd3f9b8883e5d0"

DATA_DIR="${DATA_DIR:-data}"
mkdir -p "$DATA_DIR"

fetch() {
  local url="$1" dest="$2"
  if [ -f "$dest" ]; then
    echo "[ws5] present: $dest"
  else
    echo "[ws5] fetching $url"
    curl -sS -o "$dest" "$url"
  fi
}

fetch "$COUNTS_URL" "$DATA_DIR/GSE157330_counts.csv.gz"
fetch "$MATRIX_URL" "$DATA_DIR/GSE157330_series_matrix.txt.gz"

echo "[ws5] verifying pinned checksum"
ACTUAL=$(sha256sum "$DATA_DIR/GSE157330_counts.csv.gz" | awk '{print $1}')
if [ "$ACTUAL" != "$COUNTS_SHA" ]; then
  echo "[ws5] FATAL: counts checksum mismatch" >&2
  echo "  expected $COUNTS_SHA" >&2
  echo "  actual   $ACTUAL" >&2
  exit 1
fi
echo "[ws5] checksum OK"

echo "[ws5] running analysis"
python3 ws5_gse157330_stage_trend.py \
  "$DATA_DIR/GSE157330_counts.csv.gz" \
  "$DATA_DIR/GSE157330_series_matrix.txt.gz" \
  results.json

echo "[ws5] done -> results.json"
