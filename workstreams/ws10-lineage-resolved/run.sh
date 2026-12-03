#!/usr/bin/env bash
# WS10: lineage-resolved selective dependencies.
# Joins DepMap 26Q3 Chronos to Sanger Cell Model Passports by ACH id, then tests
# whether each selective dependency is concentrated in one lineage.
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

# ---- DepMap dependency matrix ----
if [ ! -f "$MATRIX" ]; then
  echo "[ws10] fetching DepMap 26Q3 gene_effect.csv (447 MB)"
  curl -sSL -C - -o "$MATRIX" "$DEPMAP_URL"
fi
echo "[ws10] verifying DepMap checksum"
ACTUAL=$(sha256sum "$MATRIX" | awk '{print $1}')
if [ "$ACTUAL" != "$DEPMAP_SHA" ]; then
  echo "[ws10] FATAL: DepMap checksum mismatch" >&2
  echo "  expected $DEPMAP_SHA" >&2
  echo "  actual   $ACTUAL" >&2
  exit 1
fi
echo "[ws10] checksum OK"

# ---- Cell Model Passports lineage metadata ----
if [ ! -f "$CMP" ]; then
  echo "[ws10] fetching Cell Model Passports model list"
  curl -sSL -o "$CMP" "$CMP_URL"
fi

# ---- WS9 ranking is an input: regenerate it if absent ----
RANKING="${RANKING:-}"
if [ -z "$RANKING" ] || [ ! -f "$RANKING" ]; then
  echo "[ws10] WS9 ranking not supplied; regenerating it"
  if [ -f "../ws9-selective-dependencies/ws9_selective_dependencies.py" ]; then
    python3 "../ws9-selective-dependencies/ws9_selective_dependencies.py" \
      "$MATRIX" "$DATA_DIR/ws9_ranking.json"
    RANKING="$DATA_DIR/ws9_ranking.json"
  else
    echo "[ws10] FATAL: pass RANKING=/path/to/ws9_selective_dependencies.json" >&2
    exit 1
  fi
fi

echo "[ws10] lineage-resolved analysis"
python3 ws10_lineage_resolved.py "$MATRIX" "$CMP" "$RANKING" results_lineage.json

echo "[ws10] done -> results_lineage.json"
