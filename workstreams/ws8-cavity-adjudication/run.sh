#!/usr/bin/env bash
# WS8: what is the CTE filament cavity density, and does it license a p53 link?
# Requires python3 + network (NCBI E-utilities).
set -euo pipefail
cd "$(dirname "$0")"
echo "[ws8] probing the cavity question with a positive control"
python3 ws8_cavity_adjudication.py
echo "[ws8] done -> ws8_cavity_adjudication.json"
