#!/usr/bin/env bash
# WS27: measure futility with six phrasings, not one keyword. python3 + network.
set -euo pipefail
cd "$(dirname "$0")"
echo "[ws27] measuring the futility concept across six phrasings"
python3 ws27_futility_fix.py --out ws27_futility_fix.json
echo "[ws27] done -> ws27_futility_fix.json"
