#!/usr/bin/env bash
# WS12: co-dependency structure — portfolio or duplicate?
# Requires: python3, numpy, curl. Nothing else.
set -euo pipefail

cd "$(dirname "$0")"

DEPMAP_URL="https://ndownloader.figshare.com/files/72158995"
DEPMAP_SHA="bcdcd3c13574313e80e8875444ccbe4c5f52babe4ed9eafa99ee98c7231b2599"

DATA_DIR="${DATA_DIR:-data}"
mkdir -p "$DATA_DIR"
MATRIX="$DATA_DIR/gene_effect.csv"

if [ ! -f "$MATRIX" ]; then
  echo "[ws12] fetching DepMap 26Q3 gene_effect.csv (447 MB)"
  curl -sSL -C - -o "$MATRIX" "$DEPMAP_URL"
fi
echo "[ws12] verifying DepMap checksum"
ACTUAL=$(sha256sum "$MATRIX" | awk '{print $1}')
if [ "$ACTUAL" != "$DEPMAP_SHA" ]; then
  echo "[ws12] FATAL: checksum mismatch" >&2
  echo "  expected $DEPMAP_SHA" >&2
  echo "  actual   $ACTUAL" >&2
  exit 1
fi
echo "[ws12] checksum OK"

# WS11 output is the input gene list; regenerate the chain if not supplied.
WS11="${WS11:-}"
if [ -z "$WS11" ] || [ ! -f "$WS11" ]; then
  echo "[ws12] WS11 result not supplied; regenerating the upstream chain"
  if [ -f "../ws9-selective-dependencies/ws9_selective_dependencies.py" ] && \
     [ -f "../ws10-lineage-resolved/ws10_lineage_resolved.py" ] && \
     [ -f "../ws11-therapeutic-window/ws11_therapeutic_window.py" ]; then
    CMP="$DATA_DIR/model_list_latest.csv.gz"
    GTEX="$DATA_DIR/gtex_median_tpm.gct.gz"
    [ -f "$CMP" ]  || curl -sSL -o "$CMP" "https://cog.sanger.ac.uk/cmp/download/model_list_latest.csv.gz"
    [ -f "$GTEX" ] || curl -sSL -o "$GTEX" "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"
    python3 "../ws9-selective-dependencies/ws9_selective_dependencies.py" "$MATRIX" "$DATA_DIR/ws9.json"
    python3 "../ws10-lineage-resolved/ws10_lineage_resolved.py" "$MATRIX" "$CMP" "$DATA_DIR/ws9.json" "$DATA_DIR/ws10.json"
    python3 "../ws11-therapeutic-window/ws11_therapeutic_window.py" "$MATRIX" "$CMP" "$GTEX" "$DATA_DIR/ws10.json" "$DATA_DIR/ws11.json"
    WS11="$DATA_DIR/ws11.json"
  else
    echo "[ws12] FATAL: pass WS11=/path/to/ws11_therapeutic_window.json" >&2
    exit 1
  fi
fi

echo "[ws12] co-dependency analysis"
python3 ws12_codependency.py "$MATRIX" "$WS11" results_codependency.json

echo "[ws12] done -> results_codependency.json"
