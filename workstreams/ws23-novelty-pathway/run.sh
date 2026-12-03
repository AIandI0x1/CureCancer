#!/usr/bin/env bash
# WS23: redo the novelty audit at pathway level. Requires python3 + network (NCBI E-utilities).
set -euo pipefail
cd "$(dirname "$0")"
echo "[ws23] re-running the novelty audit at three breadths"
python3 ws23_novelty_pathway.py --out results_novelty_pathway.json
echo "[ws23] done -> results_novelty_pathway.json"
