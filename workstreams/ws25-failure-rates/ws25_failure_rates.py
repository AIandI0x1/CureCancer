#!/usr/bin/env python3
"""
WS25: real failure rates for cancer agents — the denominator WS24 was missing.

WHY THIS EXISTS
---------------
WS24 built a negative-results index and then refused to call its intervention
ranking a failure rate, because it had no denominator:

    "These are USAGE-WEIGHTED stop counts, not failure rates. Cyclophosphamide
     appears because it is a backbone agent in hundreds of trials, not because
     it is uniquely disappointing. A real failure rate needs the denominator —
     all trials using that agent — which this query does not retrieve."

This retrieves the denominator.

METHOD
------
For each agent, ask ClinicalTrials.gov two things:
  1. totalCount  — how many cancer trials used this intervention at all
  2. totalCount filtered to TERMINATED and to WITHDRAWN — how many stopped

Then:
  stop_rate = (terminated + withdrawn) / total

That is a real rate, not a count. It is the difference between "cyclophosphamide
appears 24 times in the stopped set" and "cyclophosphamide trials stop at X%."

WHAT THIS STILL DOES NOT TELL YOU
---------------------------------
A stop rate is not a failure rate in the sense a patient cares about. A trial can
stop for accrual and the drug can be fine. So the rate is reported BESIDE the
dominant stop reason from WS24, never instead of it. A high stop rate with an
accrual reason means the field could not recruit; a high stop rate with a
futility reason means something different.

Also: this measures REGISTERED trials. Agents tested mostly outside the registry
are undercounted, and the registry's intervention field is free text, so name
variants split a single agent across several rows.

Stdlib only. ClinicalTrials.gov v2 API, no key.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

API = "https://clinicaltrials.gov/api/v2/studies"
UA = "curecancer-failure-rate/1.0"

# Agents to measure. Chosen to span the space: backbone cytotoxics, targeted
# agents, checkpoint inhibitors, and a few that WS24 flagged.
AGENTS = [
    "cyclophosphamide", "cisplatin", "carboplatin", "paclitaxel", "docetaxel",
    "gemcitabine", "doxorubicin", "fludarabine", "rituximab", "dexamethasone",
    "prednisone", "pembrolizumab", "nivolumab", "durvalumab", "atezolizumab",
    "ipilimumab", "trastuzumab", "bevacizumab", "sorafenib", "sunitinib",
    "everolimus", "temsirolimus", "bortezomib", "lenalidomide", "azacitidine",
]

STOP_STATUSES = ["TERMINATED", "WITHDRAWN"]


def count(intr: str, cond: str, status: str | None = None) -> int | None:
    params = {
        "query.intr": intr,
        "query.cond": cond,
        "pageSize": "1",
        "countTotal": "true",
        "fields": "NCTId",
    }
    if status:
        params["filter.overallStatus"] = status
    url = f"{API}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    try:
        with urllib.request.urlopen(req, timeout=40) as r:
            d = json.loads(r.read().decode())
        tc = d.get("totalCount")
        return int(tc) if tc is not None else None
    except Exception as e:
        print(f"  [warn] {intr} status={status}: {type(e).__name__}", file=sys.stderr)
        return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--condition", default="cancer")
    ap.add_argument("--out", default="ws25_failure_rates.json")
    ap.add_argument("--sleep", type=float, default=0.35)
    args = ap.parse_args()

    started = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print(f"[ws25] condition={args.condition!r}, {len(AGENTS)} agents")

    rows = []
    for agent in AGENTS:
        total = count(agent, args.condition)
        time.sleep(args.sleep)
        if total is None:
            rows.append({"agent": agent, "error": "total count unavailable"})
            continue
        term = count(agent, args.condition, "TERMINATED")
        time.sleep(args.sleep)
        wd = count(agent, args.condition, "WITHDRAWN")
        time.sleep(args.sleep)
        comp = count(agent, args.condition, "COMPLETED")
        time.sleep(args.sleep)

        stopped = (term or 0) + (wd or 0)
        rate = (100.0 * stopped / total) if total else None
        rows.append({
            "agent": agent,
            "n_trials": total,
            "n_terminated": term,
            "n_withdrawn": wd,
            "n_completed": comp,
            "n_stopped": stopped,
            "stop_rate_pct": round(rate, 1) if rate is not None else None,
        })
        print(f"  {agent:18} total={total:5}  stopped={stopped:4}  "
              f"rate={rate:5.1f}%" if rate is not None else f"  {agent}: no rate")

    measured = [r for r in rows if r.get("stop_rate_pct") is not None]
    if not measured:
        print("[ws25] FATAL: no agent produced a rate — refusing to report an empty table",
              file=sys.stderr)
        return 2

    measured.sort(key=lambda r: -r["stop_rate_pct"])
    rates = [r["stop_rate_pct"] for r in measured]
    mean_rate = sum(rates) / len(rates)

    # ---- does a usage-weighted stop COUNT predict the stop RATE? ----
    # WS24 refused to call its ranking a failure rate because it had no
    # denominator. This measures whether that caution was warranted.
    def spearman(xs, ys):
        n = len(xs)
        if n < 3:
            return None
        rx = {v: i for i, v in enumerate(sorted(xs))}
        ry = {v: i for i, v in enumerate(sorted(ys))}
        a = [rx[v] for v in xs]
        b = [ry[v] for v in ys]
        ma, mb = sum(a) / n, sum(b) / n
        num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
        den = (sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b)) ** 0.5
        return (num / den) if den else None

    totals = [r["n_trials"] for r in measured]
    rho_usage_rate = spearman(totals, rates)

    cross_check = {
        "question": (
            "WS24 ranked agents by stop COUNT and explicitly refused to call it a failure "
            "rate. Was that caution warranted?"
        ),
        "spearman_total_trials_vs_stop_rate": (
            round(rho_usage_rate, 3) if rho_usage_rate is not None else None
        ),
        "interpretation": (
            "A correlation near zero between how often an agent is used and how often its "
            "trials stop means usage tells you nothing about reliability. A negative "
            "correlation means widely-tested agents stop LESS often — consistent with "
            "well-established agents having known-safe protocols and better-powered designs."
        ),
    }

    out = {
        "query": {
            "condition": args.condition,
            "source": "ClinicalTrials.gov API v2 (countTotal=true)",
            "retrieved_at": started,
            "stop_statuses": STOP_STATUSES,
        },
        "n_agents": len(measured),
        "mean_stop_rate_pct": round(mean_rate, 1),
        "min_stop_rate_pct": min(rates),
        "max_stop_rate_pct": max(rates),
        "ranked_by_stop_rate": measured,
        "usage_vs_rate_cross_check": cross_check,
        "all_rows": rows,
        "what_this_is": (
            "A real stop rate per agent: (TERMINATED + WITHDRAWN) / all registered cancer trials "
            "using that intervention. This is the denominator WS24 lacked."
        ),
        "what_this_is_NOT": (
            "A failure rate in the sense a patient cares about. A trial can stop for accrual with "
            "the drug perfectly fine. Read each rate BESIDE the dominant stop reason from WS24. "
            "High rate + accrual reason means the field could not recruit; high rate + futility "
            "reason means something different."
        ),
        "honest_limitations": [
            "Measures REGISTERED trials only; agents tested mostly outside the registry are undercounted.",
            "The intervention field is free text, so name variants split one agent across rows (e.g. brand vs generic).",
            "query.intr matches the intervention field broadly; a trial listing an agent as a comparator may be included.",
            "TERMINATED and WITHDRAWN are not the same: withdrawn often means never started.",
            "A stop rate is not an efficacy signal and must not be read as one.",
            "Not medical advice.",
        ],
        "medical_advice": False,
    }
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print(f"\n[ws25] {len(measured)} agents measured, mean stop rate {mean_rate:.1f}% "
          f"(range {min(rates):.1f}–{max(rates):.1f}%)")
    print(f"[ws25] wrote {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
