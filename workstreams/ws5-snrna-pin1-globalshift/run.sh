#!/usr/bin/env bash
# WS5 part 1: GSE261807 single-nucleus PIN1 pseudobulk + global-shift correction.
# Reproduces results_pseudobulk.json and results_globalshift.json from pinned GEO data.
# Requires: python3, numpy, awk, curl, tar. Nothing else.
set -euo pipefail

cd "$(dirname "$0")"

BASE="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE261nnn/GSE261807/suppl"
RAW_URL="$BASE/GSE261807_RAW.tar"
MATRIX_URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE261nnn/GSE261807/matrix/GSE261807_series_matrix.txt.gz"
RAW_SHA="d6e22443b169d67a26a9c0b2f47b2a2efb2a7f419259b1788f185162a1c6ca5c"

DATA_DIR="${DATA_DIR:-data}"
mkdir -p "$DATA_DIR"

# ---- fetch ----
if [ ! -f "$DATA_DIR/GSE261807_RAW.tar" ]; then
  echo "[ws5] fetching 5.4GB GSE261807_RAW.tar (this takes a while)"
  curl -sS -o "$DATA_DIR/GSE261807_RAW.tar" "$RAW_URL"
fi
if [ ! -f "$DATA_DIR/GSE261807_series_matrix.txt.gz" ]; then
  curl -sS -o "$DATA_DIR/GSE261807_series_matrix.txt.gz" "$MATRIX_URL"
fi

# ---- extract ----
if [ ! -d "$DATA_DIR/gse261807" ]; then
  echo "[ws5] extracting archive"
  mkdir -p "$DATA_DIR/gse261807"
  tar -xf "$DATA_DIR/GSE261807_RAW.tar" -C "$DATA_DIR/gse261807"
fi

# ---- pseudobulk per donor ----
# Aggregating 27M nonzeros x 28 donors in pure Python is too slow; awk does it at C speed.
mkdir -p "$DATA_DIR/gse261807/pb"
for f in "$DATA_DIR"/gse261807/*_matrix.mtx.gz; do
  pre=$(basename "$f" _matrix.mtx.gz)
  case "$pre" in *_raw) continue ;; esac
  if [ -f "$DATA_DIR/gse261807/pb/${pre}.tsv" ]; then continue; fi
  echo "[ws5] pseudobulk $pre"
  zcat "$f" | awk -v OFS='\t' 'NR>3 {s[$1]+=$3} END {for (g in s) print g, s[g]}' \
    > "$DATA_DIR/gse261807/pb/${pre}.tsv"
done

# ---- analysis ----
echo "[ws5] pseudobulk contrast (CTE vs Control)"
python3 ws5_gse261807_pseudobulk.py "$DATA_DIR/gse261807" results_pseudobulk.json

echo "[ws5] global-shift correction"
python3 ws5_gse261807_globalshift.py "$DATA_DIR/gse261807" results_pseudobulk.json results_globalshift.json

echo "[ws5] done -> results_pseudobulk.json, results_globalshift.json"

echo "[ws5] cell-type-resolved test"
python3 ws5_gse261807_celltype.py "$DATA_DIR/gse261807" results_celltype.json

echo "[ws5] done -> results_pseudobulk.json, results_globalshift.json, results_celltype.json"
