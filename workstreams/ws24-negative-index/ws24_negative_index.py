#!/usr/bin/env python3
"""
WS24: a negative-results index for cancer trials — what was tried and why it stopped.

WHY THIS EXISTS
---------------
Twenty-five workstreams in this repo tried to find a novel cancer target from
public data and produced a well-audited null result. The reason is structural:
the bottleneck is not hypothesis generation. DepMap alone yields thousands of
"selective dependencies" per lineage. The scarce resource is knowing which
hypotheses are already known, already tested, or already failed.

That knowledge exists but is not indexed. Terminated trials are under-published,
negative results sit in supplements, and discontinued programmes vanish. Every
generation re-tests the same dead ends.

ClinicalTrials.gov records WHY a trial stopped, in a free-text field
(`statusModule.whyStopped`). Nobody aggregates it. This does.

WHAT IT PRODUCES
----------------
For a given condition and phase set, every TERMINATED / WITHDRAWN / SUSPENDED
study with:
  - the stated reason, normalised into a small set of categories
  - the intervention and condition
  - phase, enrolment, dates

Then a ranked table of the most common stop reasons, and a list of the
interventions that stopped most often — which is the "do not retry this without
a new argument" list.

THE HONEST LIMIT, STATED UP FRONT
---------------------------------
`whyStopped` is free text written by a human under no schema. It is misspelled,
abbreviated, and sometimes absent. Normalisation is a heuristic and will
misclassify some entries. The raw string is always preserved beside the category
so a reader can check the classification rather than trust it.

This index records what sponsors SAID. It does not verify that the stated reason
is the true reason.

Stdlib only. Uses the ClinicalTrials.gov v2 API, which needs no key.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter
from datetime import datetime, timezone

API = "https://clinicaltrials.gov/api/v2/studies"
UA = "curecancer-negative-index/1.0"

FIELDS = ",".join([
    "NCTId", "BriefTitle", "WhyStopped", "Phase", "EnrollmentCount",
    "StartDate", "CompletionDate", "Condition", "InterventionName",
    "OverallStatus", "LeadSponsorName",
])

# Stop-reason categories. Order matters: first match wins, so the more specific
# patterns come first. Each pattern is matched case-insensitively against the
# raw whyStopped string.
CATEGORIES = [
    ("efficacy_or_futility", r"futil|ineffectiv|no (?:efficacy|benefit|difference)|lack of (?:efficacy|benefit)|"
                             r"did not (?:meet|show)|poor (?:efficacy|results?)|not (?:effective|superior)|"
                             r"interim analysis|futility analysis|efficacy"),
    ("safety_or_toxicity", r"toxicit|adverse|safety|side effect|harm|death|fatal|"
                           r"dose.limiting|dlts?\b"),
    ("accrual", r"accru|recrut|recruit|enrol|insufficient (?:activity|patients|participants|interest)|"
                r"poor (?:accrual|recruitment|enrolment|enrollment)|insufficient (?:accrual|patients)|"
                r"low (?:accrual|enrollment)|unable to (?:recruit|enroll)|"
                r"not enough (?:patients|participants)|inadequate (?:accrual|enrollment)"),
    ("programme_discontinued", r"discontinu|development programme|development program|"
                              r"fulfilled post-marketing|end of agreement|no longer (?:develop|pursu)|"
                              r"deprioriti|discontinuation"),
    ("funding_or_sponsor", r"fund|sponsor|budget|financial|grant|cost|company (?:decision|closure)|"
                           r"business|commercial|portfolio|strateg|prioriti|r&d|"
                           r"resource|staffing|manufactur"),
    ("regulatory_or_irb", r"irb|ethic|regulat|fda|ema|approval|institutional review|"
                          r"dsmb|data safety monitoring|monitoring board"),
    ("supply_or_logistics", r"supply|drug unavailable|product|shipment|covid|pandemic|"
                            r"logistic|site closure|site clos|pharmacy"),
    ("interim_result_other", r"interim|preliminary|new (?:data|information|evidence)|"
                             r"external (?:data|evidence)|competing (?:trial|study)|"
                             r"practice chang|standard of care chang"),
    ("design_or_protocol", r"protocol|design|amendment|endpoint|feasib|"
                           r"technical|methodolog|validation"),
    ("pi_or_site_departure", r"investigator|\bpi\b|staff|personnel|"
                             r"relocat|retire|left the (?:institution|trust)"),
    ("compliance_or_interest", r"compliance|adherence|not enough interest|"
                               r"limited candidate pool|no satisfactory|interest"),
    ("dosing_or_schedule", r"dos(?:e|ing) schedule|suboptimal dos|schedule"),
    ("administrative_unspecified", r"administrative|other|unspecified|no reason|"
                                   r"not (?:provided|stated)|unknown"),
]


def categorise(raw: str | None) -> str:
    if not raw or not str(raw).strip():
        return "not_stated"
    s = str(raw).lower()
    for name, pat in CATEGORIES:
        if re.search(pat, s):
            return name
    return "unclassified"


def fetch_page(cond: str, statuses: list[str], page_token: str | None,
               page_size: int = 200) -> dict:
    params = {
        "query.cond": cond,
        "filter.overallStatus": ",".join(statuses),
        "pageSize": str(page_size),
        "fields": FIELDS,
    }
    if page_token:
        params["pageToken"] = page_token
    url = f"{API}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=45) as r:
        return json.loads(r.read().decode())


def parse_study(s: dict) -> dict | None:
    p = s.get("protocolSection", {})
    idm = p.get("identificationModule", {})
    st = p.get("statusModule", {})
    des = p.get("designModule", {})
    arm = p.get("armsInterventionsModule", {})
    cond = p.get("conditionsModule", {})
    spon = p.get("sponsorCollaboratorsModule", {})

    nct = idm.get("nctId")
    if not nct:
        return None
    raw = st.get("whyStopped")
    interventions = [i.get("name") for i in (arm.get("interventions") or []) if i.get("name")]
    return {
        "nct_id": nct,
        "title": idm.get("briefTitle"),
        "status": st.get("overallStatus"),
        "why_stopped_raw": raw,
        "why_stopped_category": categorise(raw),
        "phase": (des.get("phases") or [None])[0],
        "enrollment": (des.get("enrollmentInfo") or {}).get("count"),
        "start": (st.get("startDateStruct") or {}).get("date"),
        "completion": (st.get("completionDateStruct") or {}).get("date"),
        "conditions": cond.get("conditions") or [],
        "interventions": interventions,
        "sponsor": (spon.get("leadSponsor") or {}).get("name"),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--condition", default="cancer")
    ap.add_argument("--statuses", default="TERMINATED,WITHDRAWN,SUSPENDED")
    ap.add_argument("--max-studies", type=int, default=2000)
    ap.add_argument("--out", default="ws24_negative_index.json")
    ap.add_argument("--sleep", type=float, default=0.3)
    args = ap.parse_args()

    statuses = [s.strip() for s in args.statuses.split(",") if s.strip()]
    started = datetime.now(timezone.utc)
    print(f"[ws24] condition={args.condition!r} statuses={statuses} cap={args.max_studies}")

    studies: list[dict] = []
    token = None
    pages = 0
    while len(studies) < args.max_studies:
        try:
            page = fetch_page(args.condition, statuses, token)
        except Exception as e:
            print(f"[ws24] fetch error on page {pages}: {type(e).__name__}: {e}", file=sys.stderr)
            break
        pages += 1
        for s in page.get("studies", []):
            rec = parse_study(s)
            if rec:
                studies.append(rec)
            if len(studies) >= args.max_studies:
                break
        token = page.get("nextPageToken")
        print(f"[ws24] page {pages}: total {len(studies)}")
        if not token:
            break
        time.sleep(args.sleep)

    if not studies:
        print("[ws24] FATAL: no studies retrieved — refusing to report an empty index",
              file=sys.stderr)
        return 2

    # ---- aggregation ----
    cat_counts = Counter(s["why_stopped_category"] for s in studies)
    phase_counts = Counter(s["phase"] or "NA" for s in studies)
    status_counts = Counter(s["status"] for s in studies)

    # interventions that stopped most often — the "do not retry without a new
    # argument" list. Counted per intervention name, case-insensitive.
    interv = Counter()
    interv_reasons: dict[str, Counter] = {}
    for s in studies:
        for name in s["interventions"]:
            key = name.strip().lower()
            if not key or len(key) < 3:
                continue
            interv[key] += 1
            interv_reasons.setdefault(key, Counter())[s["why_stopped_category"]] += 1

    # A raw stop count tracks HOW OFTEN an agent is used, not how often it fails.
    # Cyclophosphamide tops this list because it is a backbone agent in hundreds
    # of trials, not because it is uniquely disappointing. So the ranking below
    # excludes non-specific entries and is labelled as a usage-weighted count,
    # not a failure rate. A true failure rate needs the denominator (all trials
    # using that agent), which this query does not retrieve.
    NON_SPECIFIC = {
        "placebo", "laboratory biomarker analysis", "radiation therapy",
        "pharmacological study", "other", "drug", "procedure", "biological",
        "behavioral", "device", "diagnostic test", "dietary supplement",
        "best available therapy", "standard of care", "observation",
        "quality-of-life assessment", "questionnaire", "survey",
        "computed tomography", "magnetic resonance imaging", "positron emission tomography",
        "ultrasonography", "ultrasound", "mammography", "biopsy", "blood sample",
        "tissue sample", "surgery", "chemotherapy", "immunotherapy", "radiotherapy",
    }
    top_interventions = []
    for name, n in interv.most_common(200):
        if n < 2:
            break
        if name in NON_SPECIFIC:
            continue
        top_interventions.append({
            "intervention": name,
            "n_stopped": n,
            "reasons": dict(interv_reasons[name].most_common()),
        })
        if len(top_interventions) >= 25:
            break

    # per-category examples with raw strings, so the classification is checkable
    examples: dict[str, list] = {}
    for s in studies:
        c = s["why_stopped_category"]
        examples.setdefault(c, [])
        if len(examples[c]) < 5 and s["why_stopped_raw"]:
            examples[c].append({
                "nct_id": s["nct_id"],
                "raw": s["why_stopped_raw"],
                "interventions": s["interventions"][:3],
            })

    n_total = len(studies)
    n_stated = sum(1 for s in studies if s["why_stopped_raw"])
    out = {
        "query": {
            "condition": args.condition,
            "statuses": statuses,
            "cap": args.max_studies,
            "source": "ClinicalTrials.gov API v2",
            "retrieved_at": started.strftime("%Y-%m-%dT%H:%M:%SZ"),
            "pages_fetched": pages,
        },
        "n_studies": n_total,
        "n_with_stated_reason": n_stated,
        "pct_with_stated_reason": round(100.0 * n_stated / n_total, 1),
        "by_status": dict(status_counts),
        "by_phase": dict(phase_counts),
        "by_stop_reason": dict(cat_counts.most_common()),
        "top_stopped_interventions": top_interventions,
        "intervention_ranking_caveat": (
            "These are USAGE-WEIGHTED stop counts, not failure rates. Cyclophosphamide and "
            "cisplatin appear because they are backbone agents in hundreds of trials, not "
            "because they are uniquely disappointing. Non-specific entries (placebo, "
            "laboratory biomarker analysis, radiation therapy) are excluded. A true failure "
            "rate needs the denominator — all trials using that agent — which this query does "
            "not retrieve. Do not read this list as 'do not retry these'."
        ),
        "examples_per_category": examples,
        "studies": studies,
        "what_this_is": (
            "An index of what cancer trials stopped, as stated by their sponsors, normalised "
            "into stop-reason categories. The raw string is preserved beside every category so "
            "the classification can be checked rather than trusted."
        ),
        "honest_limitations": [
            "whyStopped is free text written by a human under no schema: misspelled, abbreviated, sometimes absent.",
            "Normalisation is a first-match heuristic and will misclassify some entries; the raw string is kept for that reason.",
            "This records what sponsors SAID, not the true reason. A sponsor may state 'administrative' when the real reason is futility.",
            "ClinicalTrials.gov is not the whole record: many failures are never registered, and negative results often go unpublished even when registered.",
            "Condition matching uses the registry's own condition field, which is inconsistent across sponsors.",
            "A high stop count for an intervention is not proof it does not work; it may reflect a crowded field or a repurposed drug tested widely.",
        ],
        "medical_advice": False,
    }
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print(f"\n[ws24] {n_total} studies, {n_stated} with a stated reason "
          f"({out['pct_with_stated_reason']}%)")
    print("[ws24] stop reasons:")
    for c, n in cat_counts.most_common():
        print(f"    {c:28} {n:5}  ({100.0*n/n_total:4.1f}%)")
    print(f"\n[ws24] wrote {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
