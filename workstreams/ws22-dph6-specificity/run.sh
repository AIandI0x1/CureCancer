#!/usr/bin/env bash
# WS22: is the DPH6 enrichment specific, or is it the whole diphthamide pathway?
# Requires: python3, numpy, curl. Nothing else.
set -euo pipefail
cd "$(dirname "$0")"

DEPMAP_URL="https://ndownloader.figshare.com/files/72158995"
DEPMAP_SHA="bcdcd3c13574313e80e8875444ccbe4c5f52babe4ed9eafa99ee98c7231b2599"
CMP_URL="https://cog.sanger.ac.uk/cmp/download/model_list_latest.csv.gz"

DATA_DIR="${DATA_DIR:-data}"
mkdir -p "$DATA_DIR"
MATRIX="$DATA_DIR/gene_effect.csv"
CMP="$DATA_DIR/model_list_latest.csv.gz"

if [ ! -f "$MATRIX" ]; then
  echo "[ws22] fetching DepMap 26Q3 gene_effect.csv (447 MB)"
  curl -sSL -C - -o "$MATRIX" "$DEPMAP_URL"
fi
echo "[ws22] verifying DepMap checksum"
ACTUAL=$(sha256sum "$MATRIX" | awk '{print $1}')
if [ "$ACTUAL" != "$DEPMAP_SHA" ]; then
  echo "[ws22] FATAL: checksum mismatch" >&2
  echo "  expected $DEPMAP_SHA" >&2
  echo "  actual   $ACTUAL" >&2
  exit 1
fi
echo "[ws22] checksum OK"

[ -f "$CMP" ] || { echo "[ws22] fetching Cell Model Passports model list"; curl -sSL -o "$CMP" "$CMP_URL"; }

echo "[ws22] DPH6 specificity analysis"
python3 ws22_dph6_specificity.py "$MATRIX" "$CMP" results_specificity.json

echo "[ws22] done -> results_specificity.json"
