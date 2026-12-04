#!/usr/bin/env python3
"""
WS27: fix the futility measurement — WS26's single-word match missed the larger half.

WHY THIS EXISTS
---------------
WS26 measured futility per phase using one query:

    AREA[WhyStopped]FUTILITY

and reported that futility is 0.5% of Phase 1 stops and 3.8% of Phase 3 stops.
Its own limitations section admitted the defect:

    "AREA[WhyStopped] is a text match, so it catches trials whose stated reason
     contains 'futility' and misses ones that say 'lack of efficacy' or 'no
     benefit' without the word."

That is not a footnote. It is the measurement. A sponsor writing "lack of
efficacy" is describing exactly the same event as one writing "futility", and
the registry does not normalise the field. So WS26's futility share was a lower
bound on a keyword, not a measurement of the concept.

This workstream measures the concept with multiple phrasings, reports each
separately so the reader can see which words carry the signal, and then
recomputes the phase gradient on the union.

METHOD
------
For each phase, count trials whose stated stop reason matches each of a set of
phrasings, then take the union. The union is approximated as the sum of
per-phrase counts minus an overlap estimate; because a single whyStopped string
can contain two phrases, the sum is an UPPER bound and the largest single phrase
is a LOWER bound. Both are reported. The truth is between them.

Phrasings probed:
    FUTILITY            "futility"
    LACK OF EFFICACY    "lack of efficacy"
    INEFFECTIVE         "ineffective"
    NO BENEFIT          "no benefit"
    NOT EFFECTIVE       "not effective"
    POOR EFFICACY       "poor efficacy"
    DISEASE PROGRESSION "disease progression"   (control: a different concept)

DISEASE PROGRESSION is included as a control. It is a real stop reason but it is
not futility — it means the patient progressed, not that the drug failed as a
class. If it dwarfs the futility phrasings, that tells us the registry's
"efficacy-adjacent" vocabulary is dominated by a different event.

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
UA = "curecancer-futility-fix/1.0"

PHASES = ["EARLY_PHASE1", "PHASE1", "PHASE2", "PHASE3", "PHASE4"]

# phrase label -> the exact string sent to AREA[WhyStopped]
PHRASES = {
    "futility": "FUTILITY",
    "lack_of_efficacy": "LACK OF EFFICACY",
    "ineffective": "INEFFECTIVE",
    "no_benefit": "NO BENEFIT",
    "not_effective": '"NOT EFFECTIVE"',
    "poor_efficacy": "POOR EFFICACY",
}
# control: efficacy-adjacent but a different concept
CONTROL = {"disease_progression": "DISEASE PROGRESSION"}

FUTILITY_PHRASES = list(PHRASES.keys())


def count(cond: str, phase: str | None, why: str | None) -> int | None:
    params = {
        "query.cond": cond,
        "pageSize": "1",
        "countTotal": "true",
        "fields": "NCTId",
    }
    adv = []
    if phase:
        adv.append(f"AREA[Phase]{phase}")
    if why:
        adv.append(f"AREA[WhyStopped]{why}")
        # whyStopped is only populated for stopped trials. Without this filter a
        # phrase can match on other indexed fields and return the whole corpus —
        # which is exactly what "NOT EFFECTIVE" did before it was quoted.
        params["filter.overallStatus"] = "TERMINATED,WITHDRAWN,SUSPENDED"
    if adv:
        params["filter.advanced"] = " AND ".join(adv)
    url = f"{API}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    try:
        with urllib.request.urlopen(req, timeout=40) as r:
            d = json.loads(r.read().decode())
        tc = d.get("totalCount")
        return int(tc) if tc is not None else None
    except Exception as e:
        print(f"  [warn] phase={phase} why={why}: {type(e).__name__}", file=sys.stderr)
        return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--condition", default="cancer")
    ap.add_argument("--out", default="ws27_futility_fix.json")
    ap.add_argument("--sleep", type=float, default=0.35)
    args = ap.parse_args()

    started = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print(f"[ws27] condition={args.condition!r}")

    # ---- corpus totals per phase (denominator) ----
    phase_totals = {}
    for ph in PHASES:
        t = count(args.condition, ph, None)
        phase_totals[ph] = t
        time.sleep(args.sleep)
    all_total = count(args.condition, None, None)
    time.sleep(args.sleep)
    print(f"[ws27] corpus: ALL={all_total}, " +
          ", ".join(f"{p}={phase_totals[p]}" for p in PHASES))

    # ---- per-phrase counts, whole corpus ----
    print("\n[ws27] per-phrase counts (whole corpus):")
    phrase_totals = {}
    for label, term in {**PHRASES, **CONTROL}.items():
        n = count(args.condition, None, term)
        phrase_totals[label] = n
        print(f"  {label:20} {n}")
        time.sleep(args.sleep)

    # ---- per-phrase per-phase ----
    print("\n[ws27] per-phrase by phase:")
    grid = {}
    for label, term in PHRASES.items():
        grid[label] = {}
        for ph in PHASES:
            n = count(args.condition, ph, term)
            grid[label][ph] = n
            time.sleep(args.sleep)
        print(f"  {label:20} " + "  ".join(f"{p}={grid[label][p]}" for p in PHASES))

    # ---- sanity guard: a phrase cannot exceed the corpus ----
    # This is the check that would have caught the unquoted "NOT EFFECTIVE"
    # matching 124,767 trials. A count larger than the corpus is not a finding,
    # it is a broken query.
    bad = {l: n for l, n in phrase_totals.items()
           if n is not None and all_total is not None and n > all_total * 0.5}
    if bad:
        print(f"[ws27] FATAL: phrase counts exceed half the corpus — query is broken: {bad}",
              file=sys.stderr)
        return 3

    # ---- the union bounds, per phase ----
    # LOWER bound: the single largest phrase (no double counting possible).
    # UPPER bound: the sum of all phrases (assumes no string carries two).
    print("\n[ws27] futility union bounds by phase:")
    union = {}
    for ph in PHASES:
        vals = [grid[l][ph] or 0 for l in FUTILITY_PHRASES]
        lo = max(vals) if vals else 0
        hi = sum(vals)
        total = phase_totals.get(ph) or 0
        union[ph] = {
            "n_trials": total,
            "lower_bound": lo,
            "upper_bound": hi,
            "lower_pct_of_trials": round(100.0 * lo / total, 2) if total else None,
            "upper_pct_of_trials": round(100.0 * hi / total, 2) if total else None,
        }
        print(f"  {ph:14} trials={total:6}  lower={lo:4} ({union[ph]['lower_pct_of_trials']}%)  "
              f"upper={hi:4} ({union[ph]['upper_pct_of_trials']}%)")

    # ---- WS26's single-phrase figure, for the comparison ----
    ws26_futility = {ph: (grid["futility"][ph] or 0) for ph in PHASES}
    print("\n[ws27] WS26 used the FUTILITY phrase alone:")
    for ph in PHASES:
        print(f"  {ph:14} {ws26_futility[ph]}")

    # ---- does the phase gradient survive the wider net? ----
    lo_series = [union[p]["lower_pct_of_trials"] for p in PHASES
                 if union[p]["lower_pct_of_trials"] is not None]
    hi_series = [union[p]["upper_pct_of_trials"] for p in PHASES
                 if union[p]["upper_pct_of_trials"] is not None]
    lo_ratio = (lo_series[3] / lo_series[1]) if len(lo_series) > 3 and lo_series[1] else None
    hi_ratio = (hi_series[3] / hi_series[1]) if len(hi_series) > 3 and hi_series[1] else None

    out = {
        "query": {
            "condition": args.condition,
            "source": "ClinicalTrials.gov API v2 (countTotal=true, AREA[WhyStopped])",
            "retrieved_at": started,
            "phrases": PHRASES,
            "control_phrase": CONTROL,
        },
        "corpus": {"all_phases": all_total, "by_phase": phase_totals},
        "phrase_totals": phrase_totals,
        "phrase_by_phase": grid,
        "futility_union_by_phase": union,
        "ws26_single_phrase_by_phase": ws26_futility,
        "phase3_over_phase1_ratio": {
            "lower_bound_basis": round(lo_ratio, 2) if lo_ratio else None,
            "upper_bound_basis": round(hi_ratio, 2) if hi_ratio else None,
            "ws26_single_phrase": (
                round((ws26_futility["PHASE3"] / phase_totals["PHASE3"])
                      / (ws26_futility["PHASE1"] / phase_totals["PHASE1"]), 2)
                if phase_totals.get("PHASE1") and phase_totals.get("PHASE3")
                and ws26_futility["PHASE1"] else None
            ),
        },
        "what_this_fixes": (
            "WS26 measured futility with one keyword. A sponsor writing 'lack of efficacy' "
            "describes the same event and was not counted. This measures the concept with six "
            "phrasings and reports the union as a bounded interval rather than a point."
        ),
        "why_bounded_not_exact": (
            "A single whyStopped string can contain two phrasings, so summing them double-counts. "
            "The largest single phrase is a lower bound (cannot double-count); the sum is an upper "
            "bound. The truth is between them and this API cannot resolve it without reading every "
            "string."
        ),
        "honest_limitations": [
            "AREA[WhyStopped] is still a text match: a sponsor writing 'did not meet its primary endpoint' is not caught by any phrase here.",
            "The union is a bounded interval, not a point estimate; the width is reported.",
            "DISEASE PROGRESSION is included as a control and is a different concept, not futility.",
            "Registered trials only; the field is free text and inconsistently completed.",
            "A futility stop is not the same as a drug that does not work — it is a trial that stopped for that stated reason.",
            "Not medical advice.",
        ],
        "medical_advice": False,
    }
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print(f"\n[ws27] Phase3/Phase1 futility ratio: lower-bound basis {lo_ratio}, "
          f"upper-bound basis {hi_ratio}")
    print(f"[ws27] wrote {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
