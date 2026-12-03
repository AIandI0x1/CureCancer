#!/usr/bin/env bash
# WS9: selective cancer dependency discovery from DepMap 26Q3.
# Reproduces results_ranking.json and results_validation.json from the pinned
# figshare file. Requires: python3, numpy, curl. Nothing else.
set -euo pipefail

cd "$(dirname "$0")"

URL="https://ndownloader.figshare.com/files/72158995"
SHA="bcdcd3c13574313e80e8875444ccbe4c5f52babe4ed9eafa99ee98c7231b2599"

DATA_DIR="${DATA_DIR:-data}"
mkdir -p "$DATA_DIR"
MATRIX="$DATA_DIR/gene_effect.csv"

if [ ! -f "$MATRIX" ]; then
  echo "[ws9] fetching DepMap 26Q3 gene_effect.csv (447 MB)"
  curl -sSL -C - -o "$MATRIX" "$URL"
fi

echo "[ws9] verifying pinned checksum"
ACTUAL=$(sha256sum "$MATRIX" | awk '{print $1}')
if [ "$ACTUAL" != "$SHA" ]; then
  echo "[ws9] FATAL: checksum mismatch" >&2
  echo "  expected $SHA" >&2
  echo "  actual   $ACTUAL" >&2
  exit 1
fi
echo "[ws9] checksum OK"

echo "[ws9] ranking selective dependencies"
python3 ws9_selective_dependencies.py "$MATRIX" results_ranking.json

echo "[ws9] validating the ranking (3 checks)"
python3 ws9_validation.py "$MATRIX" results_ranking.json results_validation.json

echo "[ws9] done -> results_ranking.json, results_validation.json"
