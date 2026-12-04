#!/usr/bin/env bash
# WS25: real stop rates per agent — the denominator WS24 lacked. python3 + network.
set -euo pipefail
cd "$(dirname "$0")"
echo "[ws25] measuring stop rates against the registry denominator"
python3 ws25_failure_rates.py --out ws25_failure_rates.json
echo "[ws25] done -> ws25_failure_rates.json"
