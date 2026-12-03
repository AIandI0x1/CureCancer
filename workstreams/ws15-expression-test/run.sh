#!/usr/bin/env bash
# WS15: independent expression test of the C3orf38 co-essentiality hypothesis.
# Requires: python3, numpy, curl. Nothing else.
set -euo pipefail

cd "$(dirname "$0")"

MTX_URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE36nnn/GSE36133/matrix/GSE36133_series_matrix.txt.gz"
PLAT_URL="https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL15nnn/GPL15308/soft/GPL15308_family.soft.gz"

DATA_DIR="${DATA_DIR:-data}"
mkdir -p "$DATA_DIR"
MTX="$DATA_DIR/GSE36133_series_matrix.txt.gz"
SOFT="$DATA_DIR/GPL15308_family.soft.gz"
PLAT="$DATA_DIR/gpl_table.tsv"

[ -f "$MTX" ]  || { echo "[ws15] fetching GSE36133 series matrix (~45 MB)"; curl -sSL -o "$MTX" "$MTX_URL"; }
[ -f "$SOFT" ] || { echo "[ws15] fetching GPL15308 annotation (~99 MB)"; curl -sSL -o "$SOFT" "$PLAT_URL"; }

if [ ! -f "$PLAT" ]; then
  echo "[ws15] extracting platform table"
  zcat "$SOFT" | sed -n '/platform_table_begin/,/platform_table_end/p' > "$PLAT"
fi

echo "[ws15] expression test"
python3 ws15_expression_test.py "$MTX" "$PLAT" results_expression_test.json

echo "[ws15] done -> results_expression_test.json"
