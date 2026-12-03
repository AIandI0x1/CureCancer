#!/usr/bin/env bash
# WS20: two-gate test — who could a CD123/diphtheria-toxin therapy reach?
# Requires: python3, numpy, curl. Nothing else.
set -euo pipefail

cd "$(dirname "$0")"

DEPMAP_URL="https://ndownloader.figshare.com/files/72158995"
DEPMAP_SHA="bcdcd3c13574313e80e8875444ccbe4c5f52babe4ed9eafa99ee98c7231b2599"
CCLE_URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE36nnn/GSE36133/matrix/GSE36133_series_matrix.txt.gz"
PLAT_URL="https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL15nnn/GPL15308/soft/GPL15308_family.soft.gz"
PRISM_CL_URL="https://ndownloader.figshare.com/files/36794589"
CMP_URL="https://cog.sanger.ac.uk/cmp/download/model_list_latest.csv.gz"

DATA_DIR="${DATA_DIR:-data}"
mkdir -p "$DATA_DIR"
MATRIX="$DATA_DIR/gene_effect.csv"
CCLE="$DATA_DIR/GSE36133_series_matrix.txt.gz"
SOFT="$DATA_DIR/GPL15308_family.soft.gz"
PLAT="$DATA_DIR/gpl_table.tsv"
PRISM_CL="$DATA_DIR/prism_cl.csv"
CMP="$DATA_DIR/model_list_latest.csv.gz"

if [ ! -f "$MATRIX" ]; then
  echo "[ws20] fetching DepMap 26Q3 gene_effect.csv (447 MB)"
  curl -sSL -C - -o "$MATRIX" "$DEPMAP_URL"
fi
echo "[ws20] verifying DepMap checksum"
ACTUAL=$(sha256sum "$MATRIX" | awk '{print $1}')
if [ "$ACTUAL" != "$DEPMAP_SHA" ]; then
  echo "[ws20] FATAL: DepMap checksum mismatch" >&2
  echo "  expected $DEPMAP_SHA" >&2
  echo "  actual   $ACTUAL" >&2
  exit 1
fi
echo "[ws20] checksum OK"

[ -f "$CCLE" ]     || { echo "[ws20] fetching CCLE expression (~45 MB)"; curl -sSL -o "$CCLE" "$CCLE_URL"; }
[ -f "$SOFT" ]     || { echo "[ws20] fetching GPL15308 annotation (~99 MB)"; curl -sSL -o "$SOFT" "$PLAT_URL"; }
[ -f "$PRISM_CL" ] || { echo "[ws20] fetching PRISM cell-line map"; curl -sSL -o "$PRISM_CL" "$PRISM_CL_URL"; }
[ -f "$CMP" ]      || { echo "[ws20] fetching Cell Model Passports model list"; curl -sSL -o "$CMP" "$CMP_URL"; }

if [ ! -f "$PLAT" ]; then
  echo "[ws20] extracting platform table"
  zcat "$SOFT" | sed -n '/platform_table_begin/,/platform_table_end/p' > "$PLAT"
fi

echo "[ws20] two-gate analysis"
python3 ws20_two_gate.py "$CCLE" "$PLAT" "$PRISM_CL" "$MATRIX" results_two_gate.json "$CMP"

echo "[ws20] done -> results_two_gate.json"
