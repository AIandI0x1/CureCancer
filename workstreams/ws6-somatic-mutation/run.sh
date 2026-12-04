#!/usr/bin/env bash
# WS6: is CTE somatic mutation answered, and can this repo reproduce it? python3 + network.
set -euo pipefail
cd "$(dirname "$0")"
echo "[ws6] establishing the published state of CTE somatic mutation"
python3 ws6_somatic_mutation.py
echo "[ws6] done -> ws6_somatic_mutation.json"
