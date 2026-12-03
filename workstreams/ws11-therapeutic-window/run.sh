#!/usr/bin/env bash
# WS11: therapeutic window — dependency vs normal-tissue expression.
# Joins DepMap 26Q3 + Cell Model Passports lineage + GTEx v8 median TPM.
# Requires: python3, numpy, curl. Nothing else.
set -euo pipefail

cd "$(dirname "$0")"

DEPMAP_URL="https://ndownloader.figshare.com/files/72158995"
DEPMAP_SHA="bcdcd3c13574313e80e8875444ccbe4c5f52babe4ed9eafa99ee98c7231b2599"
CMP_URL="https://cog.sanger.ac.uk/cmp/download/model_list_latest.csv.gz"
GTEX_URL="https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"

DATA_DIR="${DATA_DIR:-data}"
mkdir -p "$DATA_DIR"
MATRIX="$DATA_DIR/gene_effect.csv"
CMP="$DATA_DIR/model_list_latest.csv.gz"
GTEX="$DATA_DIR/gtex_median_tpm.gct.gz"

if [ ! -f "$MATRIX" ]; then
  echo "[ws11] fetching DepMap 26Q3 gene_effect.csv (447 MB)"
  curl -sSL -C - -o "$MATRIX" "$DEPMAP_URL"
fi
echo "[ws11] verifying DepMap checksum"
ACTUAL=$(sha256sum "$MATRIX" | awk '{print $1}')
if [ "$ACTUAL" != "$DEPMAP_SHA" ]; then
  echo "[ws11] FATAL: DepMap checksum mismatch" >&2
  echo "  expected $DEPMAP_SHA" >&2
  echo "  actual   $ACTUAL" >&2
  exit 1
fi
echo "[ws11] checksum OK"

[ -f "$CMP" ]   || { echo "[ws11] fetching Cell Model Passports model list"; curl -sSL -o "$CMP" "$CMP_URL"; }
[ -f "$GTEX" ]  || { echo "[ws11] fetching GTEx v8 median TPM"; curl -sSL -o "$GTEX" "$GTEX_URL"; }

# WS10 output is an input; regenerate if the caller did not supply one.
WS10="${WS10:-}"
if [ -z "$WS10" ] || [ ! -f "$WS10" ]; then
  echo "[ws11] WS10 result not supplied; regenerating lineage assignment"
  if [ -f "../ws10-lineage-resolved/ws10_lineage_resolved.py" ] && \
     [ -f "../ws9-selective-dependencies/ws9_selective_dependencies.py" ]; then
    python3 "../ws9-selective-dependencies/ws9_selective_dependencies.py" \
      "$MATRIX" "$DATA_DIR/ws9_ranking.json"
    python3 "../ws10-lineage-resolved/ws10_lineage_resolved.py" \
      "$MATRIX" "$CMP" "$DATA_DIR/ws9_ranking.json" "$DATA_DIR/ws10_lineage.json"
    WS10="$DATA_DIR/ws10_lineage.json"
  else
    echo "[ws11] FATAL: pass WS10=/path/to/ws10_lineage_resolved.json" >&2
    exit 1
  fi
fi

echo "[ws11] therapeutic-window analysis"
python3 ws11_therapeutic_window.py "$MATRIX" "$CMP" "$GTEX" "$WS10" results_window.json

echo "[ws11] done -> results_window.json"
