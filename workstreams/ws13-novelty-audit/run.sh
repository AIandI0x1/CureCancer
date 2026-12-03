#!/usr/bin/env bash
# WS13: novelty audit of the candidate list against live PubMed.
# Requires: python3 (stdlib only), curl not needed (uses urllib).
set -euo pipefail

cd "$(dirname "$0")"

echo "[ws13] pass 1: PubMed counts for 28 genes (4 queries each)"
python3 ws13_novelty_audit.py results_counts.json

echo "[ws13] pass 2: read the titles behind the counts and classify them"
python3 ws13b_novelty_verification.py results_verification.json

echo "[ws13] done -> results_counts.json, results_verification.json"
echo "[ws13] NOTE: counts drift as PubMed grows; the query timestamp is recorded in each artifact."
