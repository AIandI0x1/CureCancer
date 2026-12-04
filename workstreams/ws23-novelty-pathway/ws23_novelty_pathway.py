#!/usr/bin/env python3
"""
WS23: redo the novelty audit at pathway level, because the first one was wrong.

WHY THIS EXISTS
---------------
WS13 concluded DPH6 was NOVEL with "0 dependency studies", using the query:

    DPH6 AND (dependency OR essential OR CRISPR) AND cancer

That query returns 0 PubMed hits. It is also structurally incapable of finding
the relevant literature, because the papers that matter name the PATHWAY
(diphthamide), not the gene symbol. Running the same question one level up:

    diphthamide AND (dependency OR essential) AND cancer

returns 11 hits, including two 2026 PNAS papers from the Vogelstein/Kinzler lab
at Johns Hopkins that work directly on this pathway as a therapeutic mechanism.

The defect is not that WS13 searched badly. It is that a gene-symbol query
cannot detect pathway-level prior art, and WS13 reported "0" as if it meant
"nothing exists" rather than "my query found nothing".

WHAT THIS DOES
--------------
For each candidate gene, run THREE queries at increasing breadth and report all
three, so the reader can see how the answer changes with scope:

    narrow   <GENE> AND (dependency OR essential OR CRISPR) AND cancer
    pathway  <PATHWAY> AND (dependency OR essential) AND cancer
    therapy  <PATHWAY> AND (toxin OR immunotoxin OR tagraxofusp OR ADPRT)

A gene is only NOVEL if the pathway and therapy queries are also empty. Anything
else is PRIOR ART AT PATHWAY LEVEL, which is a weaker claim than "novel" and a
much more honest one.

Stdlib only. Uses NCBI E-utilities, which need no key for this volume.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
UA = "curecancer-novelty-audit/2.0"

# gene -> the pathway/process name a paper would actually use
GENES = {
    "DPH6": "diphthamide",
    "DPH3": "diphthamide",
    # C3orf38 has NO defined pathway in the literature. Three papers mention it
    # (PMID 36003381 TMB risk model, 34139469 ketogenic-diet methylome,
    # 19347865 older) and none assigns it to a pathway or process. Mapping it to
    # its own symbol made the "pathway" query a byte-for-byte duplicate of the
    # gene query, so the pathway arm carried no independent information. None
    # means the pathway arm is skipped and the verdict says so.
    "C3orf38": None,
    "DARS2": "aspartyl-tRNA synthetase",
    "ATP1B3": "Na/K-ATPase",
    "KNTC1": "kinetochore",
    "CENPP": "centromere",
}


def esearch(term: str, retmax: int = 20) -> tuple[int, list[str]]:
    q = urllib.parse.urlencode({
        "db": "pubmed", "term": term, "retmode": "json", "retmax": retmax,
    })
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


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="ws23_novelty_pathway.json")
    ap.add_argument("--sleep", type=float, default=0.4, help="pause between E-utilities calls")
    args = ap.parse_args()

    checked_at = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    results = []

    for gene, pathway in GENES.items():
        # The therapy arm asks whether the PATHWAY has been used as a therapeutic
        # mechanism, so it must search the pathway term, not the gene symbol.
        # Narrowing it to the gene (DPH6 AND toxin...) drops the count from 125 to
        # 4 and hides exactly the literature this arm exists to find.
        therapy_term = pathway if pathway else gene
        queries = {
            "narrow": f'{gene} AND (dependency OR essential OR CRISPR) AND cancer',
            "therapy": f'{therapy_term} AND (toxin OR immunotoxin OR tagraxofusp OR ADPRT)',
        }
        if pathway:
            queries["pathway"] = f'{pathway} AND (dependency OR essential) AND cancer'
        else:
            # No pathway term: record the skip explicitly instead of silently
            # running the gene symbol again under the "pathway" label.
            queries["pathway"] = None
        entry = {"gene": gene, "pathway": pathway, "queries": {}}
        print(f"\n=== {gene} (pathway: {pathway}) ===")
        for scope, term in queries.items():
            if term is None:
                # The pathway arm was deliberately skipped: this gene has no
                # defined pathway, so there is no term to search. Record the skip
                # rather than running the gene symbol under a misleading label.
                entry["queries"][scope] = {
                    "term": None,
                    "skipped": True,
                    "reason": "no pathway defined for this gene in the literature",
                    "count": None,
                }
                print(f"  {scope:8} SKIPPED (no pathway defined)")
                continue
            try:
                count, ids = esearch(term)
            except Exception as e:
                entry["queries"][scope] = {"term": term, "error": f"{type(e).__name__}: {e}"}
                print(f"  {scope:8} ERROR {e}")
                continue
            time.sleep(args.sleep)
            titles = []
            if ids:
                summ = esummary(ids[:10])
                for pid in ids[:10]:
                    rec = summ.get(pid, {})
                    if rec.get("title"):
                        titles.append({
                            "pmid": pid,
                            "title": rec["title"],
                            "journal": rec.get("source", ""),
                            "date": rec.get("pubdate", ""),
                        })
                time.sleep(args.sleep)
            entry["queries"][scope] = {"term": term, "count": count, "top_titles": titles}
            print(f"  {scope:8} count={count}")
            for t in titles[:3]:
                print(f"           {t['pmid']} ({t['date']}) {t['title'][:88]}")

        narrow = entry["queries"].get("narrow", {}).get("count", 0)
        path = entry["queries"].get("pathway", {}).get("count", 0)
        therapy = entry["queries"].get("therapy", {}).get("count", 0)

        no_pathway = entry["pathway"] is None

        if no_pathway:
            # There is no pathway term to test, so the pathway arm cannot
            # contribute. The verdict rests on the gene and therapy arms alone,
            # and it must say that the pathway question was never asked rather
            # than implying it was answered.
            if narrow == 0 and therapy == 0:
                verdict = "NO PATHWAY DEFINED — GENE ARM ONLY"
                note = ("this gene has no defined pathway in the literature, so the "
                        "pathway query was skipped rather than run against the gene "
                        "symbol again. Both remaining arms are empty, but that is a "
                        "weaker statement than NOVEL: the pathway question is "
                        "unanswered, not answered negatively.")
            else:
                verdict = "NO PATHWAY DEFINED — GENE ARM HAS HITS"
                note = ("this gene has no defined pathway, so the pathway query was "
                        "skipped. The gene arm returned hits, but a hit is not "
                        "automatically a dependency study — check the titles before "
                        "reading this as prior art.")
        elif narrow == 0 and path == 0 and therapy == 0:
            verdict = "NOVEL"
            note = "no prior art at gene, pathway, or therapeutic level"
        elif narrow == 0 and (path > 0 or therapy > 0):
            verdict = "PRIOR ART AT PATHWAY LEVEL"
            note = ("the gene symbol returns nothing, but the pathway it belongs to is "
                    "actively studied. The gene-level claim may still be unexamined; the "
                    "pathway-level claim is not novel.")
        else:
            verdict = "PRIOR ART"
            note = ("the gene symbol itself returns hits. Whether those hits are "
                    "dependency studies must be read from the titles, not assumed "
                    "from the count.")

        entry["verdict"] = verdict
        entry["note"] = note
        results.append(entry)
        print(f"  -> {verdict}")

    out = {
        "checked_at": checked_at,
        "source": "NCBI PubMed E-utilities",
        "why": (
            "WS13 reported DPH6 as NOVEL on a query that returned 0 hits. That query "
            "required the gene symbol, so it could not see the pathway literature. This "
            "re-runs the question at three breadths and reports all three."
        ),
        "verdicts": {r["gene"]: r["verdict"] for r in results},
        "results": results,
        "honest_limitations": [
            "PubMed abstracts only; a paper that discusses the pathway without naming it in the abstract is still missed.",
            "Counts are not relevance: a hit may be tangential, and a zero may reflect indexing rather than absence.",
            "Pathway-level prior art does not mean the specific gene-level claim has been tested; it means the surrounding claim has.",
            "This audit cannot tell whether a paper's finding agrees with mine, only that it exists.",
            "Not medical advice.",
        ],
        "medical_advice": False,
    }
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print("\n" + "=" * 70)
    for r in results:
        print(f"  {r['gene']:10} {r['verdict']}")
    print(f"\nwrote {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
