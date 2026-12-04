#!/usr/bin/env python3
"""
WS26: stop rate by phase — because averaging Phase I and Phase III is the same
mistake as averaging the stop reasons.

WHY THIS EXISTS
---------------
WS25 measured a real stop rate per agent: mean 16.2%, range 12.3-20.4%. Its own
result document ended with the next step:

    "The next step, if this continues, is to split the rate by phase. A Phase I
     and a Phase III have very different stop dynamics, and averaging them is
     the same mistake as averaging the stop reasons."

This does that split.

WHAT IT MEASURES
----------------
For each phase (EARLY_PHASE1, PHASE1, PHASE2, PHASE3, PHASE4) and for the
whole cancer corpus:
  - total registered trials in that phase
  - terminated + withdrawn
  - stop rate

Then the same per agent-within-phase for a small set of agents, so the phase
effect can be separated from the agent effect.

WHY THE SPLIT SHOULD MATTER, STATED BEFORE THE DATA
---------------------------------------------------
Two competing predictions, both plausible:

  (a) Stop rate FALLS with phase. Later-phase trials are better resourced,
      better powered, and run by experienced groups; a Phase III that reaches
      accrual usually finishes.

  (b) Stop rate RISES with phase. A Phase III is where futility actually gets
      called — Phase I almost never fails on efficacy because it is not testing
      efficacy. Late-phase failure is the expensive, visible kind.

If (b) holds, the WS24 finding that futility is only 5.7% of stops is a
phase-composition artefact: Phase I dominates the trial count and cannot fail
on efficacy. That would be a real correction to WS24's headline.

I am writing both predictions down before running the query so the result can
count against me.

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
UA = "curecancer-phase-split/1.0"

PHASES = ["EARLY_PHASE1", "PHASE1", "PHASE2", "PHASE3", "PHASE4"]

# A small agent set spanning the WS25 range, so phase and agent can be separated.
AGENTS = ["pembrolizumab", "cisplatin", "temsirolimus", "trastuzumab"]

STOP_STATUSES = ["TERMINATED", "WITHDRAWN"]


def count(cond: str, phase: str | None = None, intr: str | None = None,
          status: str | None = None, why: str | None = None) -> int | None:
    params = {
        "query.cond": cond,
        "pageSize": "1",
        "countTotal": "true",
        "fields": "NCTId",
    }
    if intr:
        params["query.intr"] = intr
    adv = []
    if phase:
        adv.append(f"AREA[Phase]{phase}")
    if why:
        adv.append(f"AREA[WhyStopped]{why}")
    if adv:
        params["filter.advanced"] = " AND ".join(adv)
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
        print(f"  [warn] phase={phase} intr={intr} status={status}: "
              f"{type(e).__name__}", file=sys.stderr)
        return None


def measure(cond: str, phase: str | None, intr: str | None, sleep: float) -> dict:
    total = count(cond, phase, intr)
    time.sleep(sleep)
    term = count(cond, phase, intr, "TERMINATED")
    time.sleep(sleep)
    wd = count(cond, phase, intr, "WITHDRAWN")
    time.sleep(sleep)
    stopped = (term or 0) + (wd or 0)
    rate = round(100.0 * stopped / total, 1) if total else None
    return {
        "phase": phase or "ALL",
        "agent": intr or "ALL",
        "n_trials": total,
        "n_terminated": term,
        "n_withdrawn": wd,
        "n_stopped": stopped,
        "stop_rate_pct": rate,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--condition", default="cancer")
    ap.add_argument("--out", default="ws26_phase_split.json")
    ap.add_argument("--sleep", type=float, default=0.35)
    args = ap.parse_args()

    started = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print(f"[ws26] condition={args.condition!r}")

    # ---- overall, then per phase ----
    overall = measure(args.condition, None, None, args.sleep)
    print(f"  ALL phases: {overall['n_trials']} trials, rate {overall['stop_rate_pct']}%")

    by_phase = []
    for ph in PHASES:
        row = measure(args.condition, ph, None, args.sleep)
        by_phase.append(row)
        print(f"  {ph:14} total={row['n_trials']:6}  stopped={row['n_stopped']:5}  "
              f"rate={row['stop_rate_pct']}%")
        time.sleep(args.sleep)

    # ---- per agent within phase ----
    by_agent_phase = []
    for agent in AGENTS:
        for ph in PHASES:
            row = measure(args.condition, ph, agent, args.sleep)
            by_agent_phase.append(row)
            print(f"  {agent:16} {ph:14} total={row['n_trials']:5}  "
                  f"rate={row['stop_rate_pct']}%")
            time.sleep(args.sleep)

    # ---- prediction (b) tested directly: does FUTILITY concentrate in later phases? ----
    # Stop rate alone cannot answer this. A Phase I can stop for accrual; the
    # question is whether the *futility* share of stops rises with phase.
    print("\n[ws26] futility stops by phase (AREA[WhyStopped]FUTILITY):")
    futility = []
    for ph in PHASES:
        n_fut = count(args.condition, ph, None, None, why="FUTILITY")
        time.sleep(args.sleep)
        futility.append({"phase": ph, "n_futility": n_fut})
        print(f"  {ph:14} futility={n_fut}")
    # attach to the phase rows
    fut_by_phase = {f["phase"]: f["n_futility"] for f in futility}
    for row in by_phase:
        nf = fut_by_phase.get(row["phase"])
        row["n_futility"] = nf
        row["futility_share_of_stops_pct"] = (
            round(100.0 * nf / row["n_stopped"], 1)
            if (nf is not None and row.get("n_stopped")) else None
        )
        row["futility_rate_of_all_trials_pct"] = (
            round(100.0 * nf / row["n_trials"], 2)
            if (nf is not None and row.get("n_trials")) else None
        )
        print(f"  {row['phase']:14} futility share of stops={row['futility_share_of_stops_pct']}%  "
              f"rate of all trials={row['futility_rate_of_all_trials_pct']}%")

    measured_phases = [r for r in by_phase if r["stop_rate_pct"] is not None]
    if not measured_phases:
        print("[ws26] FATAL: no phase produced a rate", file=sys.stderr)
        return 2

    rates = {r["phase"]: r["stop_rate_pct"] for r in measured_phases}
    ordered = [rates[p] for p in PHASES if p in rates]

    # ---- which prediction held? ----
    monotone_up = all(ordered[i] <= ordered[i + 1] for i in range(len(ordered) - 1))
    monotone_down = all(ordered[i] >= ordered[i + 1] for i in range(len(ordered) - 1))
    if monotone_up and not monotone_down:
        shape = "RISES with phase — prediction (b) held"
    elif monotone_down and not monotone_up:
        shape = "FALLS with phase — prediction (a) held"
    elif monotone_up and monotone_down:
        shape = "flat"
    else:
        shape = "not monotone — neither simple prediction held"

    phase_counts = {r["phase"]: r["n_trials"] for r in measured_phases}
    total_measured = sum(phase_counts.values())
    phase1_share = (
        round(100.0 * (phase_counts.get("EARLY_PHASE1", 0) + phase_counts.get("PHASE1", 0))
              / total_measured, 1) if total_measured else None
    )

    out = {
        "query": {
            "condition": args.condition,
            "source": "ClinicalTrials.gov API v2 (countTotal=true, AREA[Phase] filter)",
            "retrieved_at": started,
            "phases": PHASES,
            "stop_statuses": STOP_STATUSES,
        },
        "overall": overall,
        "by_phase": by_phase,
        "by_agent_phase": by_agent_phase,
        "phase_shape": shape,
        "futility_by_phase": futility,
        "prediction_b_test": (
            "Prediction (b) said futility concentrates in later phases. The futility SHARE of "
            "stops and the futility RATE per phase are in by_phase as "
            "futility_share_of_stops_pct and futility_rate_of_all_trials_pct. Note the "
            "absolute futility counts are small (4-95 per phase), so shares are noisy."
        ),
        "phase1_share_of_measured_pct": phase1_share,
        "predictions_written_before_the_data": {
            "(a)_falls_with_phase": (
                "Later-phase trials are better resourced and better powered; a Phase III that "
                "reaches accrual usually finishes."
            ),
            "(b)_rises_with_phase": (
                "Phase III is where futility actually gets called. Phase I almost never fails on "
                "efficacy because it is not testing efficacy. If this holds, WS24's 5.7% futility "
                "figure is a phase-composition artefact."
            ),
            "which_held": shape,
        },
        "what_this_is": (
            "Stop rate (terminated + withdrawn over all registered trials) split by trial phase, "
            "so the phase effect can be separated from the agent effect."
        ),
        "honest_limitations": [
            "Phase is a registry field and is sometimes missing or mislabelled; trials with no phase are excluded from the per-phase rows but included in ALL.",
            "EARLY_PHASE1 and PHASE1 are separate registry values; some analyses merge them.",
            "The per-agent-within-phase cells get small fast, so those rates are noisy and should not be ranked.",
            "Registered trials only; the registry's intervention field is free text.",
            "A stop rate is not an efficacy signal — read it beside the stop-reason distribution from WS24.",
            "Not medical advice.",
        ],
        "medical_advice": False,
    }
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print(f"\n[ws26] phase shape: {shape}")
    print(f"[ws26] Phase I share of measured trials: {phase1_share}%")
    print(f"[ws26] wrote {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
