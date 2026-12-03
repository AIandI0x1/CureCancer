#!/usr/bin/env python3
"""
WS13b: verify the novelty calls by reading the actual records.

WHY THIS EXISTS:
WS13 counted PubMed records per gene. A count is not a verdict: C3orf38 came
back with exactly 1 hit at the exact claim, which a naive threshold would call
"already studied" — but that hit is a tumour-mutational-burden risk model in
ovarian cancer that mentions the gene in passing, not a dependency study.
Counting alone would have produced a wrong answer in both directions.

This script fetches the TITLES of every record behind the counts and classifies
each as:
  - DEPENDENCY STUDY: the title indicates functional/dependency work
  - TANGENTIAL: the gene appears but the paper is about something else
A gene is only called novel if it has ZERO dependency-study titles.

That is a claim a reader can check against the printed titles.

Pure stdlib.
"""
import json
import sys
import time
import urllib.parse
import urllib.request

GENES = ["DPH6", "C3orf38", "DPH3", "CENPP", "DARS2", "ATP1B3", "ELMO2", "KNTC1"]
OUT = sys.argv[1] if len(sys.argv) > 1 else "ws13b_novelty_verification.json"

ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
SLEEP = 0.4

# A title counts as dependency work only if it names a functional/genetic
# perturbation or an essentiality claim. Deliberately conservative.
DEPENDENCY_MARKERS = (
    "dependency", "dependencies", "essential", "essentiality", "crispr",
    "knockout", "knock-out", "synthetic lethal", "vulnerability",
    "loss-of-function", "depletion", "ablation", "required for",
)


def fetch(url):
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=30) as fh:
                return json.load(fh)
        except Exception as exc:  # noqa: BLE001
            if attempt == 2:
                print(f"  WARN: {exc}", file=sys.stderr)
                return None
            time.sleep(1.5 * (attempt + 1))
    return None


def search(term, retmax=20):
    q = urllib.parse.urlencode({"db": "pubmed", "term": term,
                                "retmode": "json", "retmax": str(retmax)})
    d = fetch(f"{ESEARCH}?{q}")
    if not d:
        return None, []
    r = d["esearchresult"]
    return int(r["count"]), r.get("idlist", [])


def summaries(ids):
    if not ids:
        return {}
    q = urllib.parse.urlencode({"db": "pubmed", "id": ",".join(ids), "retmode": "json"})
    d = fetch(f"{ESUMMARY}?{q}")
    if not d:
        return {}
    out = {}
    for pid in ids:
        rec = d.get("result", {}).get(pid)
        if rec:
            out[pid] = {"title": rec.get("title", ""), "date": rec.get("pubdate", ""),
                        "journal": rec.get("fulljournalname", "")}
    return out


def classify(title):
    t = title.lower()
    return "DEPENDENCY_STUDY" if any(m in t for m in DEPENDENCY_MARKERS) else "TANGENTIAL"


def main():
    term_tmpl = "{g} AND (dependency OR essential OR CRISPR) AND cancer"
    results = []
    for g in GENES:
        term = term_tmpl.format(g=g)
        count, ids = search(term)
        time.sleep(SLEEP)
        recs = summaries(ids)
        time.sleep(SLEEP)
        classified = []
        for pid, rec in recs.items():
            classified.append({
                "pmid": pid,
                "date": rec["date"],
                "journal": rec["journal"],
                "title": rec["title"],
                "class": classify(rec["title"]),
            })
        n_dep = sum(1 for c in classified if c["class"] == "DEPENDENCY_STUDY")
        results.append({
            "gene": g,
            "query": term,
            "pubmed_count": count,
            "records_read": len(classified),
            "n_dependency_studies": n_dep,
            "verdict": "NOVEL" if n_dep == 0 else "ALREADY STUDIED",
            "records": classified,
        })
        print(f"{g:10} count={count!s:>4} read={len(classified):>3} "
              f"dependency_studies={n_dep:>2} -> {results[-1]['verdict']}", file=sys.stderr)
        for c in classified:
            print(f"    [{c['class']:17}] {c['date'][:12]:12} {c['title'][:78]}", file=sys.stderr)

    novel = [r["gene"] for r in results if r["verdict"] == "NOVEL"]
    studied = [r["gene"] for r in results if r["verdict"] == "ALREADY STUDIED"]

    out = {
        "method": {
            "source": "NCBI PubMed E-utilities esearch + esummary",
            "query_template": term_tmpl,
            "classification": "a title counts as a dependency study only if it contains one of: "
                              + ", ".join(DEPENDENCY_MARKERS),
            "why_counts_are_not_enough": "C3orf38 returns exactly 1 hit at the exact claim, but that hit is a "
                                         "tumour-mutational-burden risk model that mentions the gene in passing. "
                                         "A count threshold would call it 'already studied' and be wrong.",
            "queried_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        },
        "results": results,
        "novel_after_reading_titles": novel,
        "already_studied_after_reading_titles": studied,
        "honesty_limitations": [
            "Title classification is a heuristic: a dependency study could be titled in a way that misses the markers, and a tangential paper could use one of them.",
            "Only the titles of up to 20 records per gene were read; a gene with more hits than that was not exhaustively checked.",
            "Gene symbol ambiguity is not resolved here; a synonym-based paper would be missed.",
            "Absence of a dependency study is not absence of dependency biology.",
        ],
        "medical_advice": False,
        "created_at": "2026-12-03",
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print()
    print(f"NOVEL after reading titles: {novel}")
    print(f"ALREADY STUDIED: {studied}")
    print(f"\nwrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
