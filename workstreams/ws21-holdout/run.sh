#!/usr/bin/env bash
# WS21: held-out validation of the selectivity ranking, plus a bootstrap of the
# DPH6 lineage enrichment. Requires: python3, numpy, curl. Nothing else.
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
  echo "[ws21] fetching DepMap 26Q3 gene_effect.csv (447 MB)"
  curl -sSL -C - -o "$MATRIX" "$DEPMAP_URL"
fi
echo "[ws21] verifying DepMap checksum"
ACTUAL=$(sha256sum "$MATRIX" | awk '{print $1}')
if [ "$ACTUAL" != "$DEPMAP_SHA" ]; then
  echo "[ws21] FATAL: checksum mismatch" >&2
  echo "  expected $DEPMAP_SHA" >&2
  echo "  actual   $ACTUAL" >&2
  exit 1
fi
echo "[ws21] checksum OK"

[ -f "$CMP" ] || { echo "[ws21] fetching Cell Model Passports model list"; curl -sSL -o "$CMP" "$CMP_URL"; }

echo "[ws21] part 1: split-half replication of the selectivity ranking"
python3 ws21_holdout.py "$MATRIX" results_holdout.json

echo "[ws21] part 2: bootstrap of the DPH6 lineage enrichment"
python3 ws21b_dph6_bootstrap.py "$MATRIX" "$CMP" results_dph6_bootstrap.json

echo "[ws21] done -> results_holdout.json, results_dph6_bootstrap.json"
