#!/usr/bin/env bash
# WS7: adjudicate the contact-sport cancer signal for confounding direction.
# Requires python3 only. No network: every number is transcribed from a PMID'd abstract.
set -euo pipefail
cd "$(dirname "$0")"
echo "[ws7] adjudicating seven cohort studies for confounding direction"
python3 ws7_confounding_adjudication.py
echo "[ws7] done -> ws7_confounding_adjudication.json"
