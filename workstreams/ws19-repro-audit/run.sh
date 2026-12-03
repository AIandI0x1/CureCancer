#!/usr/bin/env bash
# WS19: reproducibility audit of every CureCancer workstream.
# Static audit needs only python3 stdlib. Runtime checks (actually running each
# workstream) need their pinned deps and are documented in WS19-RESULT.md.
set -euo pipefail

cd "$(dirname "$0")"

echo "[ws19] static audit: run.sh, imports, pinning, data-source declaration"
python3 ws19_repro_audit.py .. results_audit.json

echo
echo "[ws19] done -> results_audit.json"
echo "[ws19] NOTE: this is the static half. To verify a workstream actually runs:"
echo "         python3 -m venv .venv && .venv/bin/pip install -r <ws>/requirements.txt"
echo "         cd <ws> && ../.venv/bin/python -c 'pass' && PATH=\$PWD/../.venv/bin:\$PATH ./run.sh"
