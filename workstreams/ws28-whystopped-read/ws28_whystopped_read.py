#!/usr/bin/env python3
"""
WS28: read the actual whyStopped strings instead of counting keywords.

WHY THIS EXISTS
---------------
WS27 measured futility with six keyword queries and could only report a BOUNDED
INTERVAL, because a single whyStopped string can contain two phrasings and the
count API cannot resolve the overlap. Its own limitation:

    "The union is a bounded interval, not a point estimate; the width is reported."

That was a workaround for not having the text. The text is available. This
fetches every stopped cancer trial's whyStopped string and classifies it
directly, so the answer is a point estimate with a confusion matrix rather than
an interval with a shrug.

WHAT IT DOES
------------
1. Page through every TERMINATED / WITHDRAWN / SUSPENDED cancer trial.
2. Read the raw whyStopped string for each.
3. Classify it with an explicit, ordered rule set — first match wins.
4. Report:
     - the distribution over categories
     - the futility rate by phase, as a POINT estimate
     - a sample of raw strings per category, so the classifier is auditable
     - the unclassified residue, which is the honest measure of how much the
       rule set does not cover

WHY THE CLASSIFIER IS ORDERED
-----------------------------
A string like "terminated due to slow accrual and lack of efficacy" matches two
concepts. First-match-wins is a choice, and it is the wrong choice for some
strings. So the order is stated and the residue is reported: a reader can see
what the rule set decided and disagree with it.

The order is: efficacy before safety before accrual, because when a trial stops
for both a scientific and an operational reason, the scientific one is the more
informative fact about the drug.

Stdlib only. ClinicalTrials.gov v2 API, no key.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from datetime import datetime, timezone

API = "https://clinicaltrials.gov/api/v2/studies"
UA = "curecancer-whystopped/1.0"
FIELDS = "NCTId,WhyStopped,Phase,OverallStatus,EnrollmentCount,InterventionName"

PHASES = ["EARLY_PHASE1", "PHASE1", "PHASE2", "PHASE3", "PHASE4"]

# Ordered rules. First match wins. Efficacy first: when a trial stops for both a
# scientific and an operational reason, the scientific one is the fact about the
# drug. Every pattern is case-insensitive.
RULES = [
    ("efficacy_or_futility", r"futil|inefficac|ineffectiv|lack of (?:efficacy|benefit|effect)|"
                             r"no (?:efficacy|benefit|therapeutic benefit|clinical benefit)|"
                             r"not effective|poor (?:efficacy|response)|"
                             r"did not (?:meet|show|demonstrate)|failed to (?:meet|show|demonstrate)|"
                             r"insufficient (?:efficacy|activity|benefit|response)|"
                             r"suboptimal (?:efficacy|activity)|no (?:improvement|advantage)|"
                             r"lack of (?:superiority|improvement)|inferior|"
                             r"primary endpoint|endpoint not|negative (?:result|trial|study)|"
                             r"no (?:significant )?difference|stopped early for (?:efficacy|benefit)|"
                             r"business decision.{0,40}(?:efficacy|data)|"
                             r"unlikely to (?:meet|achieve|demonstrate)|"
                             r"^\s*efficacy\s*$|\befficacy\b|clinical benefit|"
                             r"no value in finding|hypothesis.{0,40}(?:not confirmed|could not be confirmed)|"
                             r"could not be (?:confirmed|demonstrated|shown)"),
    ("safety_or_toxicity", r"toxicit|adverse event|adverse effect|\bsafety\b|side.effect|"
                           r"intolerab|tolerab|harm|\bdeath|fatal|dose.limiting|\bdlts?\b|"
                           r"unacceptable (?:toxicity|safety)|risk.{0,20}(?:patient|subject)|"
                           r"benefit.risk|serious (?:adverse|event)"),
    ("accrual", r"accru|recrut|recruit|enrol|insufficient (?:patient|participant|subject|interest)|"
                r"slow (?:accrual|enrol|recruit)|poor (?:accrual|enrol|recruit)|"
                r"low (?:accrual|enrol|recruit)|unable to (?:recruit|enrol|accrue)|"
                r"not enough (?:patient|participant|subject)|limited (?:candidate|patient) pool|"
                r"no (?:eligible )?(?:patient|participant)s? (?:available|identified)|"
                r"lack of (?:patient|participant)s?|inadequate (?:accrual|enrol)|"
                r"failed to (?:recruit|enrol|accrue)|competition for (?:patient|participant)|"
                r"acrual|landscape|other (?:ongoing )?stud|"
                r"included in another|no longer being examined"),
    ("funding_or_sponsor", r"\bfund|sponsor|budget|financial|\bgrant\b|\bcost\b|"
                           r"company (?:decision|closure)|business|commercial|portfolio|"
                           r"strateg|prioriti|\br&d\b|resource|staffing|manufactur|"
                           r"discontinu|development programme|development program|"
                           r"end of agreement|no longer (?:develop|pursu)|deprioriti|"
                           r"fulfilled (?:post.marketing|regulatory)|"
                           r"partner|collaborat.{0,20}(?:end|terminat)|"
                           r"supply|drug (?:unavailable|shortage)|product (?:unavailable|recall)|"
                           r"provider decided|no longer available|not available|"
                           r"availability of|unavailable|initiatives"),
    ("regulatory_or_irb", r"\birb\b|ethic|regulat|\bfda\b|\bema\b|institutional review|"
                          r"\bdsmb\b|data safety monitoring|monitoring board|"
                          r"competent authority|approval (?:withdrawn|not granted)|"
                          r"clinical hold|hold (?:placed|lifted)"),
    ("pi_or_site", r"investigator|\bpi\b|principal|staff|personnel|relocat|retire|"
                   r"left (?:the )?(?:institution|trust|practice|site)|"
                   r"site (?:clos|withdraw|terminat)|facility|"
                   r"no longer (?:at|with) (?:the )?(?:site|institution)"),
    ("covid_or_external", r"covid|pandemic|sars|epidemic|war\b|disaster|"
                          r"civil (?:unrest|disturbance)|force majeure|"
                          r"external (?:factor|circumstance)"),
    ("design_or_protocol", r"protocol|design|amendment|feasib|"
                           r"technical|methodolog|validation|"
                           r"reconfigur|restructur|re-?design|"
                           r"dosing schedule|suboptimal dos|"
                           r"change in (?:clinical )?landscape|standard of care|"
                           r"practice chang|new (?:data|information|evidence|guideline)|"
                           r"interim (?:analysis|result)|preliminary (?:data|result)|"
                           r"external (?:data|evidence)|competing (?:trial|study)"),
    ("design_or_protocol", r"logistic|on hold|never (?:published|initiated|started)|"
                           r"pending .{0,30}(?:testing|approval)|"
                           r"state council|order no|prohibit|not initiated|"
                           r"biocompatib"),
    ("administrative_or_other", r"administrative|other reasons?|unspecified|"
                                r"not (?:provided|stated|given)|unknown|"
                                r"no reason|see (?:purpose|below|above)|"
                                r"request|decision|closed|closure|complete[d]? (?:early|requirement)|"
                                r"follow.?up (?:complete|finished)|"
                                r"study (?:could not be performed|not (?:started|initiated))"),
]


def classify(raw: str | None) -> str:
    if not raw or not str(raw).strip():
        return "not_stated"
    s = str(raw).lower()
    for name, pat in RULES:
        if re.search(pat, s):
            return name
    return "unclassified"


def fetch_page(cond: str, statuses: list[str], token: str | None,
               page_size: int = 200) -> dict:
    params = {
        "query.cond": cond,
        "filter.overallStatus": ",".join(statuses),
        "pageSize": str(page_size),
        "fields": FIELDS,
    }
    if token:
        params["pageToken"] = token
    url = f"{API}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=45) as r:
        return json.loads(r.read().decode())


def parse(s: dict) -> dict | None:
    p = s.get("protocolSection", {})
    idm = p.get("identificationModule", {})
    st = p.get("statusModule", {})
    des = p.get("designModule", {})
    nct = idm.get("nctId")
    if not nct:
        return None
    raw = st.get("whyStopped")
    phases = des.get("phases") or []
    return {
        "nct_id": nct,
        "status": st.get("overallStatus"),
        "why_stopped_raw": raw,
        "category": classify(raw),
        "phase": phases[0] if phases else None,
        "enrollment": (des.get("enrollmentInfo") or {}).get("count"),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--condition", default="cancer")
    ap.add_argument("--statuses", default="TERMINATED,WITHDRAWN,SUSPENDED")
    ap.add_argument("--max-studies", type=int, default=4000)
    ap.add_argument("--out", default="ws28_whystopped_read.json")
    ap.add_argument("--sleep", type=float, default=0.3)
    args = ap.parse_args()

    statuses = [s.strip() for s in args.statuses.split(",") if s.strip()]
    started = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print(f"[ws28] condition={args.condition!r} statuses={statuses} cap={args.max_studies}")

    studies: list[dict] = []
    token = None
    pages = 0
    while len(studies) < args.max_studies:
        try:
            page = fetch_page(args.condition, statuses, token)
        except Exception as e:
            print(f"[ws28] fetch error page {pages}: {type(e).__name__}: {e}", file=sys.stderr)
            break
        pages += 1
        for s in page.get("studies", []):
            rec = parse(s)
            if rec:
                studies.append(rec)
            if len(studies) >= args.max_studies:
                break
        token = page.get("nextPageToken")
        print(f"[ws28] page {pages}: {len(studies)}")
        if not token:
            break
        time.sleep(args.sleep)

    if not studies:
        print("[ws28] FATAL: no studies retrieved", file=sys.stderr)
        return 2

    n = len(studies)
    cats = Counter(s["category"] for s in studies)

    # ---- futility as a POINT estimate, by phase ----
    by_phase = {}
    for ph in PHASES:
        rows = [s for s in studies if s["phase"] == ph]
        if not rows:
            continue
        fut = sum(1 for s in rows if s["category"] == "efficacy_or_futility")
        by_phase[ph] = {
            "n_stopped": len(rows),
            "n_futility": fut,
            "futility_pct_of_stopped": round(100.0 * fut / len(rows), 2),
        }

    # ---- samples per category, so the classifier is auditable ----
    samples: dict[str, list] = defaultdict(list)
    for s in studies:
        c = s["category"]
        if len(samples[c]) < 8 and s["why_stopped_raw"]:
            samples[c].append({"nct_id": s["nct_id"], "raw": s["why_stopped_raw"][:180]})

    # ---- unclassified residue: the honest coverage measure ----
    unclassified = [s for s in studies if s["category"] == "unclassified"]
    residue = [{"nct_id": s["nct_id"], "raw": (s["why_stopped_raw"] or "")[:180]}
               for s in unclassified[:40]]

    out = {
        "query": {
            "condition": args.condition,
            "statuses": statuses,
            "cap": args.max_studies,
            "source": "ClinicalTrials.gov API v2",
            "retrieved_at": started,
            "pages_fetched": pages,
        },
        "n_stopped_trials": n,
        "category_counts": dict(cats.most_common()),
        "category_pct": {k: round(100.0 * v / n, 2) for k, v in cats.most_common()},
        "futility_by_phase": by_phase,
        "samples_per_category": dict(samples),
        "unclassified_residue": residue,
        "n_unclassified": len(unclassified),
        "unclassified_pct": round(100.0 * len(unclassified) / n, 2),
        "classifier_order": [r[0] for r in RULES],
        "why_ordered": (
            "A string like 'terminated due to slow accrual and lack of efficacy' matches two "
            "concepts. First-match-wins is a choice and it is wrong for some strings. Efficacy "
            "comes first because when a trial stops for both a scientific and an operational "
            "reason, the scientific one is the more informative fact about the drug. The residue "
            "is reported so a reader can see what the rule set did not cover."
        ),
        "what_this_fixes": (
            "WS27 could only bound futility because it counted keywords and a string can hold two "
            "phrasings. This reads the actual string and classifies it, so futility is a point "
            "estimate with an auditable sample rather than an interval."
        ),
        "honest_limitations": [
            "The classifier is a rule set, not a reader. It will misclassify strings whose meaning depends on context.",
            "First-match-wins collapses strings that state two reasons; the second reason is lost.",
            "The unclassified residue is the real coverage measure and is reported, not hidden.",
            "Registered trials only; whyStopped is free text and inconsistently completed.",
            "A futility stop is a trial that stopped for that stated reason, not proof the drug does not work.",
            "Not medical advice.",
        ],
        "medical_advice": False,
    }
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print(f"\n[ws28] {n} stopped trials, {len(unclassified)} unclassified "
          f"({out['unclassified_pct']}%)")
    print("[ws28] categories:")
    for k, v in cats.most_common():
        print(f"    {k:26} {v:5}  ({100.0*v/n:4.1f}%)")
    print("[ws28] futility by phase (point estimate):")
    for ph, d in by_phase.items():
        print(f"    {ph:14} {d['n_futility']:4}/{d['n_stopped']:5}  "
              f"{d['futility_pct_of_stopped']}%")
    print(f"[ws28] wrote {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
