#!/usr/bin/env bash
# WS17: does DPH6 dependency predict eEF2-directed drug sensitivity?
# Requires: python3, numpy, curl. Nothing else.
set -euo pipefail

cd "$(dirname "$0")"

DEPMAP_URL="https://ndownloader.figshare.com/files/72158995"
DEPMAP_SHA="bcdcd3c13574313e80e8875444ccbe4c5f52babe4ed9eafa99ee98c7231b2599"
PRISM_DRC_URL="https://ndownloader.figshare.com/files/36794595"

DATA_DIR="${DATA_DIR:-data}"
mkdir -p "$DATA_DIR"
MATRIX="$DATA_DIR/gene_effect.csv"
DRC="$DATA_DIR/prism_drc.csv"

if [ ! -f "$MATRIX" ]; then
  echo "[ws17] fetching DepMap 26Q3 gene_effect.csv (447 MB)"
  curl -sSL -C - -o "$MATRIX" "$DEPMAP_URL"
fi
echo "[ws17] verifying DepMap checksum"
ACTUAL=$(sha256sum "$MATRIX" | awk '{print $1}')
if [ "$ACTUAL" != "$DEPMAP_SHA" ]; then
  echo "[ws17] FATAL: checksum mismatch" >&2
  echo "  expected $DEPMAP_SHA" >&2
  echo "  actual   $ACTUAL" >&2
  exit 1
fi
echo "[ws17] checksum OK"

if [ ! -f "$DRC" ]; then
  echo "[ws17] fetching PRISM Repurposing 20Q2 dose-response parameters (290 MB)"
  curl -sSL -o "$DRC" "$PRISM_DRC_URL"
fi

echo "[ws17] drug-proxy test"
python3 ws17_drug_proxy.py "$DRC" "$MATRIX" results_drug_proxy.json

echo "[ws17] done -> results_drug_proxy.json"
