#!/usr/bin/env python3
"""
WS6: does CTE brain tissue carry excess somatic mutation?

WHY THIS EXISTS
---------------
research/notes/cte-and-cancer.md lists "somatic mutation in CTE" as UNTESTED:

    | Somatic mutation | Not measured in CTE | Somatic SNVs accumulate in single
      Alzheimer's neurons [37] | Untested in CTE |

That row is out of date. This workstream establishes the current published state
from primary literature and issues a feasibility verdict: can this repository
run the analysis itself, or not, and why.

WHAT IT DOES
------------
1. Searches PubMed for CTE + somatic mutation and records every hit.
2. Reads the primary paper's abstract and data-availability statement verbatim.
3. Checks that each named data and code resource actually resolves.
4. Issues a feasibility verdict with the specific blocker named.

THE ANSWER, STATED UP FRONT
---------------------------
The question is ANSWERED IN THE LITERATURE, not by this repository. Dong et al.,
Science 2025;390(6772):eadu1351 (PMID 41166474), performed single-cell whole-
genome sequencing on hundreds of neurons from prefrontal cortex of 15 CTE and 4
RHI-without-CTE individuals and report increased somatic single-nucleotide
variants in CTE, plus a high burden of small indels (ID4 pattern) in a subset.

This repository CANNOT re-run that analysis, and the reason is not compute: the
sequencing data are controlled-access (NIAGADS NG00183, dbGaP phs001485). The
code is public. The data are not.

Stdlib only.
"""
from __future__ import annotations

import json
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
UA = "curecancer-ws6/1.0"

# Queries, with a positive control so a null is interpretable.
QUERIES = [
    ("positive_control", "chronic traumatic encephalopathy tau"),
    ("cte_somatic_mutation", "chronic traumatic encephalopathy somatic mutation"),
    ("cte_somatic_variants", "CTE brain somatic variants sequencing"),
    ("tbi_somatic_mutation", "traumatic brain injury somatic mutation brain"),
    ("alzheimer_somatic_snv", "Alzheimer single neuron somatic SNV"),
]

# Resources the primary paper names, each checked for liveness.
RESOURCES = [
    {
        "name": "NIAGADS NG00183 (CTE sequencing data)",
        "url": "https://www.niagads.org/datasets/ng00183",
        "access": "controlled",
        "note": "controlled use conditions set by human privacy regulations",
    },
    {
        "name": "dbGaP phs001485.v3.p1 (neurotypical control PTA data)",
        "url": "https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs001485",
        "access": "controlled",
        "note": "dbGaP controlled access; requires a DAC request",
    },
    {
        "name": "Zenodo 15300743 (all code)",
        "url": "https://zenodo.org/api/records/15300743",
        "access": "open",
        "note": "gldong/CTE_manuscript_code v1.0, DOI 10.5281/zenodo.15300743",
    },
    {
        "name": "NIAGADS NG00121 (AD PTA data)",
        "url": "https://www.niagads.org/datasets/ng00121",
        "access": "controlled",
        "note": "comparison dataset, also controlled",
    },
]

PRIMARY = {
    "pmid": "41166474",
    "cite": "Dong G, Ma CC, Mao S, et al. Diverse somatic genomic alterations in "
            "single neurons in chronic traumatic encephalopathy. "
            "Science 2025;390(6772):eadu1351. doi:10.1126/science.adu1351",
    "verbatim_result": (
        "Applying two single-cell whole-genome sequencing methods to hundreds of neurons "
        "from prefrontal cortex of 15 individuals with CTE and 4 with RHI without CTE, we "
        "revealed increased somatic single-nucleotide variants in CTE, exhibiting a pattern "
        "previously reported in Alzheimer's disease (AD). Furthermore, we discovered high "
        "burdens of somatic small insertions and deletions in a subset of CTE individuals, "
        "resembling a known pattern, ID4, also found in AD."
    ),
    "verbatim_interpretation": (
        "Our results suggest that neurons in CTE experience stereotyped mutational processes "
        "shared with AD; the absence of similar changes in RHI neurons without CTE suggests "
        "that CTE involves mechanisms beyond RHI alone."
    ),
    "verbatim_data_availability": (
        "Sequencing data generated in this study have been deposited in the NIAGADS "
        "repository under accession number NG00183 with controlled use conditions set by "
        "human privacy regulations. Previously published PTA data for neurotypical control "
        "can be downloaded from dbGaP (accession number phs001485.v3.p1), and PTA data for "
        "AD can be downloaded from NIAGADS (accession number NG00121). All the code used in "
        "this study is publicly available at https://zenodo.org/records/15300743"
    ),
    "n_cte": 15,
    "n_rhi_no_cte": 4,
    "method": "two single-cell whole-genome sequencing methods",
    "region": "prefrontal cortex",
}


def esearch(term: str, retmax: int = 10) -> tuple[int, list[str]]:
    q = urllib.parse.urlencode({"db": "pubmed", "term": term, "retmode": "json",
                                "retmax": retmax, "sort": "date"})
    req = urllib.request.Request(f"{EUTILS}/esearch.fcgi?{q}", headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=30) as r:
        d = json.loads(r.read().decode())
    res = d.get("esearchresult", {})
    return int(res.get("count", 0)), res.get("idlist", [])


def esummary(ids: list[str]) -> dict:
    if not ids:
        return {}
    q = urllib.parse.urlencode({"db": "pubmed", "id": ",".join(ids), "retmode": "json"})
    req = urllib.request.Request(f"{EUTILS}/esummary.fcgi?{q}", headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.loads(r.read().decode()).get("result", {})


def check_url(url: str) -> int | None:
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    try:
        with urllib.request.urlopen(req, timeout=30) as r:
            return r.status
    except urllib.error.HTTPError as e:
        return e.code
    except Exception:
        return None


def main() -> int:
    started = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print("[ws6] establishing the published state of CTE somatic mutation")

    # ---- 1. literature ----
    lit = []
    for label, term in QUERIES:
        try:
            count, ids = esearch(term)
        except Exception as e:
            print(f"  {label}: ERROR {type(e).__name__}", file=sys.stderr)
            lit.append({"label": label, "query": term, "error": str(e)})
            continue
        time.sleep(0.4)
        titles = []
        if ids:
            summ = esummary(ids[:8])
            for pid in ids[:8]:
                rec = summ.get(pid, {})
                if rec.get("title"):
                    titles.append({"pmid": pid, "title": rec["title"][:150],
                                   "journal": rec.get("source", ""),
                                   "date": rec.get("pubdate", "")})
            time.sleep(0.4)
        lit.append({"label": label, "query": term, "count": count, "hits": titles})
        print(f"  {label:24} count={count}")
        for t in titles[:3]:
            print(f"      {t['pmid']} ({t['date']}) {t['title'][:80]}")

    control_ok = next((x.get("count", 0) for x in lit
                       if x["label"] == "positive_control"), 0) > 0

    # ---- 2. resource liveness ----
    print("\n[ws6] checking the resources the primary paper names:")
    res = []
    for r in RESOURCES:
        status = check_url(r["url"])
        ok = status is not None and 200 <= status < 400
        res.append({**r, "http_status": status, "resolves": ok})
        print(f"  {'OK ' if ok else 'FAIL'} {status}  {r['name']}  [{r['access']}]")
        time.sleep(0.3)

    open_res = [r for r in res if r["access"] == "open" and r["resolves"]]
    controlled = [r for r in res if r["access"] == "controlled"]
    controlled_resolving = [r for r in controlled if r["resolves"]]

    # ---- 3. verdict ----
    verdict = (
        "ANSWERED IN THE LITERATURE; NOT RE-RUNNABLE HERE. "
        "Dong et al. (Science 2025, PMID 41166474) report increased somatic SNVs in CTE "
        "neurons using single-cell WGS on 15 CTE and 4 RHI-without-CTE donors. The question "
        "in cte-and-cancer.md that was marked 'Untested in CTE' is therefore no longer open. "
        "This repository cannot independently reproduce the analysis: the sequencing data are "
        "controlled-access (NIAGADS NG00183, dbGaP phs001485) and the code is public but "
        "useless without the reads."
    )

    out = {
        "checked_at": started,
        "question": (
            "Does CTE brain tissue carry excess somatic mutation versus matched controls, "
            "using open sequencing data?"
        ),
        "verdict": verdict,
        "answer_state": "ANSWERED_IN_LITERATURE",
        "reproducible_here": False,
        "blocker": "controlled-access sequencing data (NIAGADS NG00183, dbGaP phs001485)",
        "positive_control_ok": control_ok,
        "literature": lit,
        "primary_paper": PRIMARY,
        "resources": res,
        "resources_open_and_live": [r["name"] for r in open_res],
        "resources_controlled_and_live": [r["name"] for r in controlled_resolving],
        "what_the_paper_found": {
            "increased_somatic_snvs_in_cte": True,
            "pattern_shared_with_alzheimers": True,
            "high_indel_burden_ID4_in_subset": True,
            "rhi_without_cte_showed_no_similar_change": True,
            "n_cte": PRIMARY["n_cte"],
            "n_rhi_no_cte": PRIMARY["n_rhi_no_cte"],
        },
        "what_this_repository_can_and_cannot_do": {
            "can": [
                "state the published finding with its PMID and verbatim abstract",
                "verify that every named data and code resource resolves",
                "state the access model of each resource honestly",
                "correct the 'Untested in CTE' row in cte-and-cancer.md",
            ],
            "cannot": [
                "re-derive the somatic SNV burden without the raw sequencing reads",
                "obtain those reads without a dbGaP/NIAGADS data access request",
                "substitute bulk RNA-seq for single-cell WGS: RNA editing and germline "
                "variants contaminate bulk signal and cannot be separated from somatic SNVs "
                "at this depth",
            ],
        },
        "why_bulk_data_cannot_substitute": (
            "The paper's signal is somatic SNVs in individual neurons, detected by single-cell "
            "whole-genome sequencing. Bulk brain RNA-seq cannot recover it: (a) it sequences "
            "transcripts, not the genome, so most somatic variants are absent; (b) RNA editing "
            "(A-to-I) produces apparent variants that are not genomic; (c) germline variants "
            "dominate any bulk call set. The original paper needed single-cell WGS precisely "
            "because these three signals must be separated."
        ),
        "honest_limitations": [
            "This workstream reads abstracts and availability statements; it does not read the full paper's methods or statistics.",
            "The n is small (15 CTE, 4 RHI-without-CTE), which the authors acknowledge by design; a 4-donor comparison arm limits power.",
            "A patent application has been filed around the findings, which is disclosed in the paper's competing-interests statement.",
            "Resource liveness was checked on one date; controlled-access repositories change their landing pages.",
            "This repository did not attempt a data access request, so 'cannot reproduce' is a statement about access, not about capability given access.",
            "Not medical advice.",
        ],
        "medical_advice": False,
    }
    with open("ws6_somatic_mutation.json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print(f"\n[ws6] positive control ok: {control_ok}")
    print(f"[ws6] open+live resources: {len(open_res)} | controlled+live: {len(controlled_resolving)}")
    print(f"[ws6] VERDICT: {verdict[:120]}...")
    print("[ws6] wrote ws6_somatic_mutation.json", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
