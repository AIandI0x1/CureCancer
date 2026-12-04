#!/usr/bin/env bash
# WS26: stop rate by phase, plus the futility-share test. python3 + network.
set -euo pipefail
cd "$(dirname "$0")"
echo "[ws26] splitting stop rate by phase across the cancer corpus"
python3 ws26_phase_split.py --out ws26_phase_split.json
echo "[ws26] done -> ws26_phase_split.json"
