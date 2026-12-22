#!/usr/bin/env bash
# T11210 (G339:T010) WS5-EXEC reproduction: GSE261807 cell-type pseudobulk PIN1 reanalysis
# (median-ratio normalisation, expression+dispersion-matched nulls, donor-label permutation)
# plus the GSE157330 ordered-stage GLM.
# Requires: python3 + numpy, bash. No network access needed if the GEO files are already present.
#
# usage: DATA_DIR=/path/to/geo_files ./ws5_t11210_run.sh [out_dir]
#   DATA_DIR must contain (or will receive) :
#     GSE261807_RAW.tar                                   sha256 8678049850934a38bc80c1d5b627af844b4908be3a1a1fdd58863ecb8f8a3a0d
#     GSE157330_counts.csv.gz  (GEO: GSE157330_all_htseq_counts_InterNERev.csv.gz)
#                                                         sha256 809a7f8b6ee1ad124bfffa218a0d4bf1eef0ee920a37ed5461fd3f9b8883e5d0
#     GSE157330_series_matrix.txt.gz                      sha256 3959d9aa29d4711f353e81c7b1044b34c97128bb072805b0e8cbf92fc187f24e
set -euo pipefail
cd "$(dirname "$0")"

DATA_DIR="${DATA_DIR:-/home/nopenotagain/curecancer-data}"
OUT_DIR="${1:-$(mktemp -d -t ws5_t11210_XXXX)}"
mkdir -p "$OUT_DIR"

RAW="$DATA_DIR/GSE261807_RAW.tar"
C157="$DATA_DIR/GSE157330_counts.csv.gz"
[ -f "$C157" ] || C157="$DATA_DIR/GSE157330_all_htseq_counts_InterNERev.csv.gz"
M157="$DATA_DIR/GSE157330_series_matrix.txt.gz"

if [ ! -f "$RAW" ]; then
  curl -sS -o "$RAW" "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE261nnn/GSE261807/suppl/GSE261807_RAW.tar"
fi
if [ ! -f "$C157" ]; then
  C157="$DATA_DIR/GSE157330_all_htseq_counts_InterNERev.csv.gz"
  curl -sS -o "$C157" "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157330/suppl/GSE157330_all_htseq_counts_InterNERev.csv.gz"
fi
if [ ! -f "$M157" ]; then
  curl -sS -o "$M157" "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157330/matrix/GSE157330_series_matrix.txt.gz"
fi

echo "=== input provenance (measured sha256) ==="
sha256sum "$RAW" "$C157" "$M157"
echo "8678049850934a38bc80c1d5b627af844b4908be3a1a1fdd58863ecb8f8a3a0d  expected GSE261807_RAW.tar"
echo "809a7f8b6ee1ad124bfffa218a0d4bf1eef0ee920a37ed5461fd3f9b8883e5d0  expected GSE157330 counts"
echo "3959d9aa29d4711f353e81c7b1044b34c97128bb072805b0e8cbf92fc187f24e  expected GSE157330_series_matrix.txt.gz"
echo "$(sha256sum "$RAW" | cut -d' ' -f1)" | grep -qx 8678049850934a38bc80c1d5b627af844b4908be3a1a1fdd58863ecb8f8a3a0d || { echo "GSE261807_RAW.tar sha256 mismatch"; exit 1; }
echo "$(sha256sum "$C157" | cut -d' ' -f1)" | grep -qx 809a7f8b6ee1ad124bfffa218a0d4bf1eef0ee920a37ed5461fd3f9b8883e5d0 || { echo "GSE157330 counts sha256 mismatch"; exit 1; }

GX="$DATA_DIR/gse261807"
if [ ! -f "$GX/$(tar -tf "$RAW" | grep -v _raw_ | grep _matrix.mtx.gz | head -1)" ]; then
  echo "[t11210] extracting filtered matrices"
  mkdir -p "$GX"
  tar -xf "$RAW" -C "$GX"
fi

echo "=== [A] donor x cell-type genome-wide pseudobulk (WS4 marker assignment) ==="
python3 ws5_t11210_celltype_pseudobulk.py "$GX" "$OUT_DIR/pb_ct"

echo "=== [B] median-ratio cell-type PIN1 tests + GSE157330 stage trend ==="
python3 ws5_t11210_celltype_medianratio.py "$OUT_DIR/pb_ct" "$C157" "$M157" ws5_gse157330_stage_trend.py "$OUT_DIR/ws5_t11210_results.json"

echo "[t11210] results -> $OUT_DIR/ws5_t11210_results.json"
sha256sum "$OUT_DIR/ws5_t11210_results.json"
