#!/usr/bin/env bash
# WS24: index what cancer trials stopped, and why. Requires python3 + network.
set -euo pipefail
cd "$(dirname "$0")"
echo "[ws24] building the negative-results index"
python3 ws24_negative_index.py --max-studies 600 --out ws24_negative_index.json
echo "[ws24] done -> ws24_negative_index.json"
