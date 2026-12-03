#!/usr/bin/env bash
# WS16: DPH6 dependency enrichment in the tagraxofusp lineage.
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
  echo "[ws16] fetching DepMap 26Q3 gene_effect.csv (447 MB)"
  curl -sSL -C - -o "$MATRIX" "$DEPMAP_URL"
fi
echo "[ws16] verifying DepMap checksum"
ACTUAL=$(sha256sum "$MATRIX" | awk '{print $1}')
if [ "$ACTUAL" != "$DEPMAP_SHA" ]; then
  echo "[ws16] FATAL: checksum mismatch" >&2
  echo "  expected $DEPMAP_SHA" >&2
  echo "  actual   $ACTUAL" >&2
  exit 1
fi
echo "[ws16] checksum OK"

[ -f "$CMP" ] || { echo "[ws16] fetching Cell Model Passports model list"; curl -sSL -o "$CMP" "$CMP_URL"; }

echo "[ws16] DPH pathway analysis"
python3 ws16_dph_pathway.py "$MATRIX" "$CMP" results_dph_pathway.json

echo "[ws16] done -> results_dph_pathway.json"
