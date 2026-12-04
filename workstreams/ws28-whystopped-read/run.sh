#!/usr/bin/env bash
# WS28: read the actual whyStopped strings instead of counting keywords. python3 + network.
set -euo pipefail
cd "$(dirname "$0")"
echo "[ws28] reading 4000 stopped cancer trial stop reasons"
python3 ws28_whystopped_read.py --max-studies 4000 --out ws28_whystopped_read.json
echo "[ws28] done -> ws28_whystopped_read.json"
