#!/usr/bin/env python3
"""
WS13: systematic novelty audit of the candidate list.

WHY THIS EXISTS:
WS9-WS12 called DPH6 and C3orf38 "novel-looking" on the strength of two ad-hoc
web searches. That is not a claim a lab can act on. This replaces the guess with
a measured, reproducible literature count.

METHOD:
For every candidate gene, query PubMed E-utilities for the number of records
matching each of four increasingly specific queries:
  Q1  <gene>                       -- is the gene studied at all?
  Q2  <gene> AND cancer            -- any cancer literature?
  Q3  <gene> AND (dependency OR essential OR CRISPR)   -- functional dependency work?
  Q4  <gene> AND (dependency OR essential OR CRISPR) AND cancer  -- the exact claim

A gene with a high Q1 but low Q4 is well studied in general but not as a cancer
dependency: that is the interesting quadrant. A gene with low Q1 is genuinely
under-studied.

The output is a table, not a verdict. "Novel" is then defined explicitly as
Q4 == 0, and every gene's four counts are published so a reader can disagree
with the threshold.

Rate limiting: NCBI asks for <=3 requests/second without an API key. This
sleeps 0.4s between calls and retries on failure.

Pure stdlib.
"""
import json
import sys
import time
import urllib.parse
import urllib.request

CANDIDATES = [
    # the genes the earlier workstreams flagged, plus the top-window set
    "NMNAT1", "RFK", "DPH6", "C3orf38", "KLF5", "CBFB",
    "MTHFD1", "ATIC", "GART", "ATP1B3", "ELMO2", "ZEB2",
    "DARS2", "PAXIP1", "KNTC1", "PDS5A", "MARCHF5", "FOSL1",
    "CENPP", "DSCC1", "PGM3", "DPH3", "DPH1",
    # controls: genes whose status is not in doubt
    "EGFR", "BRAF", "KRAS", "TP53", "RPL5",
]

OUT = sys.argv[1] if len(sys.argv) > 1 else "ws13_novelty_audit.json"
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
SLEEP = 0.4
RETRIES = 3


def pubmed_count(term):
    """Return the number of PubMed records for a term, or None on failure."""
    params = {"db": "pubmed", "term": term, "retmode": "json", "retmax": "0"}
    url = BASE + "?" + urllib.parse.urlencode(params)
    for attempt in range(RETRIES):
        try:
            with urllib.request.urlopen(url, timeout=30) as fh:
                data = json.load(fh)
            return int(data["esearchresult"]["count"])
        except Exception as exc:  # noqa: BLE001 - network, keep retrying
            if attempt == RETRIES - 1:
                print(f"  WARN: {term!r} failed after {RETRIES} tries: {exc}", file=sys.stderr)
                return None
            time.sleep(1.5 * (attempt + 1))
    return None


def main():
    queries = {
        "q1_gene_any": "{g}",
        "q2_gene_cancer": "{g} AND cancer",
        "q3_gene_dependency": "{g} AND (dependency OR essential OR CRISPR)",
        "q4_gene_dependency_cancer": "{g} AND (dependency OR essential OR CRISPR) AND cancer",
    }

    results = []
    for g in CANDIDATES:
        row = {"gene": g}
        for key, tmpl in queries.items():
            row[key] = pubmed_count(tmpl.format(g=g))
            time.sleep(SLEEP)
        # novelty is defined explicitly: no paper at the exact claim
        q4 = row["q4_gene_dependency_cancer"]
        row["novel_by_definition"] = (q4 == 0) if q4 is not None else None
        results.append(row)
        print(f"{g:10} any={row['q1_gene_any']!s:>6} cancer={row['q2_gene_cancer']!s:>6} "
              f"dep={row['q3_gene_dependency']!s:>6} dep+cancer={row['q4_gene_dependency_cancer']!s:>6}"
              f"{'  <-- NOVEL' if row['novel_by_definition'] else ''}", file=sys.stderr)

    novel = [r["gene"] for r in results if r["novel_by_definition"]]
    well_known = [r["gene"] for r in results
                  if r["q4_gene_dependency_cancer"] is not None and r["q4_gene_dependency_cancer"] >= 5]
    failed = [r["gene"] for r in results if r["q4_gene_dependency_cancer"] is None]

    out = {
        "method": {
            "source": "NCBI PubMed E-utilities esearch",
            "queries": queries,
            "novelty_definition": "q4_gene_dependency_cancer == 0, i.e. no PubMed record combining the gene with dependency/essential/CRISPR and cancer",
            "rate_limit": f"{SLEEP}s between calls, {RETRIES} retries",
            "queried_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        },
        "results": results,
        "novel_by_definition": novel,
        "well_established": well_known,
        "query_failed": failed,
        "honesty_limitations": [
            "PubMed counts are a proxy for attention, not for truth. A gene with zero hits may be unstudied or may be studied under another symbol.",
            "Gene symbols are ambiguous (e.g. C3orf38 has aliases); a query on the symbol can miss papers that use a synonym.",
            "The dependency query uses OR of three terms, which is broad; a paper about essentiality in a non-cancer context plus the word cancer elsewhere in the abstract still counts.",
            "Absence of literature is not absence of biology, and presence of literature is not proof of a target.",
            "Counts drift as PubMed grows; the query date is recorded so the number is reproducible only approximately.",
        ],
        "medical_advice": False,
        "created_at": "2026-12-03",
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print()
    print(f"NOVEL by definition (q4 == 0): {novel}")
    print(f"WELL ESTABLISHED (q4 >= 5): {well_known}")
    if failed:
        print(f"QUERY FAILED: {failed}")
    print(f"\nwrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
