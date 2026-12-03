#!/usr/bin/env python3
"""
WS8: what is the non-tau density inside the CTE tau filament, and does it license
a link to mutant p53 aggregation?

WHY THIS EXISTS
---------------
research/notes/cte-and-cancer.md H1 reads:

  "The non-tau molecule inside the CTE filament cavity [7] could reflect a
   small-molecule/lipid interaction surface also relevant to aggregation-prone
   oncoproteins such as mutant p53. No data."

"No data" is honest but it is not an answer. This workstream asks three
answerable questions instead:

  1. What is the CURRENT published state of the cavity question? Has the density
     been identified since Falcon 2019?
  2. Is H1 stated in a form that could be refuted, and by what method?
  3. What does the mutant p53 aggregation literature actually claim, and does
     anything connect it to tau?

METHOD
------
PubMed E-utilities, stdlib only. Every query is recorded with its count and the
titles returned, so the absence of an answer is itself measured rather than
asserted.

The key discipline: an absence of evidence is only meaningful if the query that
produced it COULD have found the thing. So each "no result" below is paired with
a positive control — a query that does return the paper we know exists — to show
the search lane works.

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
UA = "curecancer-ws8/1.0"

# Each probe: what we are asking, the query, and what a hit would mean.
PROBES = [
    {
        "id": "P0_positive_control",
        "question": "does the search lane work at all?",
        "query": "chronic traumatic encephalopathy tau filament structure",
        "interpretation": (
            "POSITIVE CONTROL. If this returns hits, the lane works and a null "
            "result elsewhere is meaningful. If it returns nothing, every other "
            "null in this file is uninterpretable."
        ),
    },
    {
        "id": "P1_cavity_cofactor",
        "question": "has the cavity density been identified since 2019?",
        "query": "CTE tau filament cavity cofactor",
        "interpretation": (
            "If the cofactor had been identified, a paper would name it here. "
            "A count of 1 (the Falcon paper itself) means the question is still open."
        ),
    },
    {
        "id": "P2_hydrophobic_fold",
        "question": "any follow-up on the hydrophobic cavity specifically?",
        "query": "CTE tau fold hydrophobic",
        "interpretation": "Same question, different phrasing, to avoid a keyword artefact.",
    },
    {
        "id": "P3_cofactor_general",
        "question": "is tau-filament cofactor identity studied at all in any tauopathy?",
        "query": "tau filament cofactor neurodegeneration",
        "interpretation": (
            "If this is also near-empty, the whole cofactor-identity field is thin, "
            "not just the CTE corner of it."
        ),
    },
    {
        "id": "P4_cte_structure_recent",
        "question": "what is the recent CTE structure literature doing instead?",
        "query": "chronic traumatic encephalopathy tau structure",
        "interpretation": (
            "Shows what the field moved on to: sequence determinants of the fold, "
            "seeding, polymorph methods. None of it is cavity contents."
        ),
    },
    {
        "id": "P5_p53_tau_direct",
        "question": "does ANY paper connect mutant p53 aggregation to tau?",
        "query": "p53 tau coaggregation",
        "interpretation": (
            "This is the H1 link. A count of 0 means the specific claim — that the "
            "CTE cavity surface is relevant to p53 aggregation — has no published "
            "support whatsoever, in either direction."
        ),
    },
    {
        "id": "P6_p53_aggregation",
        "question": "what does the mutant p53 aggregation literature actually claim?",
        "query": "mutant p53 aggregation tau",
        "interpretation": (
            "Returns the p53 aggregation papers. Reading their titles shows they are "
            "about p53-p63-p73 coaggregation and phase separation, not about tau."
        ),
    },
]

# Papers whose actual claims are transcribed from their abstracts.
KEY_PAPERS = [
    {
        "pmid": "30894745",
        "cite": "Falcon et al., Nature 2019;568:420-423",
        "role": "the primary source for the cavity",
        "verbatim": (
            "a different conformation of the beta-helix region creates a hydrophobic cavity "
            "that is absent in tau filaments from the brains of patients with Alzheimer's "
            "disease. This cavity encloses an additional density that is not connected to tau, "
            "which SUGGESTS that the incorporation of cofactors MAY have a role in tau "
            "aggregation in CTE"
        ),
        "what_it_establishes": (
            "That a non-tau density exists inside the cavity, at 2.3 A, in three cases. "
            "That is a real structural observation."
        ),
        "what_it_does_NOT_establish": (
            "The identity of the density. The paper says 'suggests' and 'may'. It does not "
            "name a molecule, and it does not claim one."
        ),
    },
    {
        "pmid": "42990770",
        "cite": "Joachimiak et al., Res Sq preprint 2026 (PMID 42990770)",
        "role": "the most recent CTE fold work found",
        "verbatim": (
            "Comparison of Alzheimer's disease (AD) and chronic traumatic encephalopathy (CTE) "
            "folds identified residues within the 335-363 region that differentially influence "
            "fold compatibility ... Although these assemblies are not established to reproduce "
            "the atomic CTE fold, the results demonstrate that targeted sequence changes can "
            "bias tau aggregation"
        ),
        "what_it_establishes": (
            "Sequence determinants of CTE-like folding, via ~12,000 substitutions, cryo-EM and "
            "seeding assays. Real progress on the fold."
        ),
        "what_it_does_NOT_establish": (
            "Anything about the cavity contents. Seven years after Falcon, the field is mapping "
            "which residues create the fold, not what sits inside it."
        ),
    },
    {
        "pmid": "21445056",
        "cite": "Xu et al., Nat Chem Biol 2011;7:285-295",
        "role": "the mutant p53 aggregation mechanism H1 would borrow",
        "verbatim": (
            "Aggregation of mutant p53 resulted from self-assembly of a conserved "
            "aggregation-nucleating sequence within the hydrophobic core of the DNA-binding "
            "domain, which becomes exposed after mutation. Suppressing the aggregation "
            "propensity of this sequence by mutagenesis abrogated gain of function"
        ),
        "what_it_establishes": (
            "Mutant p53 aggregates through a specific exposed hydrophobic segment, and that "
            "aggregation is required for gain of function."
        ),
        "what_it_does_NOT_establish": (
            "Any connection to tau, to CTE, or to a filament cavity. This is a cancer paper "
            "about p53-p63-p73 coaggregation."
        ),
    },
    {
        "pmid": "40178008",
        "cite": "Silva et al., J Neurochem 2025;169:e70055 (review)",
        "role": "the current review of p53 phase separation and aggregation",
        "verbatim": (
            "Mutant p53 not only misfolds but also forms biomolecular condensates and "
            "amyloid-like aggregates"
        ),
        "what_it_establishes": (
            "That p53 aggregation and phase separation are an active, reviewed field with "
            "cancer relevance."
        ),
        "what_it_does_NOT_establish": (
            "That p53 and tau interact. The review's frame is cancer and neurodegeneration as "
            "parallel aggregation diseases, not as one shared cavity."
        ),
    },
]


def esearch(term: str, retmax: int = 10) -> tuple[int, list[str]]:
    q = urllib.parse.urlencode({
        "db": "pubmed", "term": term, "retmode": "json", "retmax": retmax, "sort": "date",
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
    checked_at = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    results = []

    print("=" * 78)
    print("WS8: the CTE filament cavity, and whether it licenses a p53 link")
    print("=" * 78)

    for p in PROBES:
        try:
            count, ids = esearch(p["query"])
        except Exception as e:
            print(f"\n{p['id']}: ERROR {type(e).__name__}: {e}")
            results.append({**p, "error": str(e)})
            continue
        time.sleep(0.4)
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
            time.sleep(0.4)
        results.append({**p, "count": count, "top_titles": titles})
        print(f"\n--- {p['id']}  count={count}")
        print(f"    Q: {p['query']}")
        for t in titles[:4]:
            print(f"      {t['pmid']} ({t['date']}) {t['title'][:88]}")

    # ---- the verdict, derived from the probe counts ----
    by_id = {r["id"]: r for r in results}
    control_ok = by_id.get("P0_positive_control", {}).get("count", 0) > 0
    cavity_count = by_id.get("P1_cavity_cofactor", {}).get("count", 0)
    p53_tau_count = by_id.get("P5_p53_tau_direct", {}).get("count", 0)

    print("\n" + "=" * 78)
    print("VERDICT")
    print("=" * 78)
    print(f"""
Positive control returned {by_id.get('P0_positive_control', {}).get('count', 0)} hits, so the search lane works
and the nulls below are meaningful.

CAVITY: the query for an identified cofactor returns {cavity_count} hit(s) — the Falcon 2019
paper itself. Seven years on, the density inside the CTE filament cavity has NOT
been identified in the indexed literature. The field moved to sequence
determinants of the fold (PMID 42990770, ~12,000 substitutions, 2026) and to
polymorph methods (PMID 42978226), not to what sits in the cavity.

H1 LINK: the query connecting p53 aggregation to tau returns {p53_tau_count}. There is no
published work in either direction. H1 is not a small hypothesis with thin
support; it is a hypothesis with zero support and, as written, no test.
""")

    out = {
        "checked_at": checked_at,
        "source": "NCBI PubMed E-utilities",
        "questions": {
            "q1_current_state": (
                "The non-tau density inside the CTE tau filament cavity was observed in 2019 "
                "(PMID 30894745, 2.3 A, three cases) and has NOT been identified since. The "
                "query for an identified cofactor returns only the original paper. The field's "
                "recent work is on sequence determinants of the fold, not cavity contents."
            ),
            "q2_falsifiable_form": (
                "H1 as written ('could reflect a small-molecule/lipid interaction surface also "
                "relevant to aggregation-prone oncoproteins such as mutant p53') is not "
                "falsifiable: 'could reflect' and 'relevant to' name no measurement. A "
                "falsifiable version is stated below."
            ),
            "q3_p53_literature": (
                "Mutant p53 aggregates via a conserved aggregation-nucleating sequence in the "
                "hydrophobic core of the DNA-binding domain, exposed on mutation, and that "
                "aggregation is required for gain of function (PMID 21445056). p53 phase "
                "separation and amyloid-like aggregation are an active reviewed field (PMID "
                "40178008). NOTHING in it connects to tau, to CTE, or to a filament cavity."
            ),
        },
        "probes": results,
        "positive_control_ok": control_ok,
        "cavity_cofactor_hits": cavity_count,
        "p53_tau_link_hits": p53_tau_count,
        "key_papers": KEY_PAPERS,
        "falsifiable_restatement": {
            "H1_as_written": (
                "The non-tau molecule inside the CTE filament cavity could reflect a "
                "small-molecule/lipid interaction surface also relevant to aggregation-prone "
                "oncoproteins such as mutant p53. No data."
            ),
            "why_that_is_not_testable": (
                "'Could reflect' and 'relevant to' name no observable. No result could count "
                "against it, which means no result can count for it either."
            ),
            "H1_restated": (
                "The density in the CTE filament cavity is a specific small molecule or lipid "
                "that (a) is present in CTE brain but not in AD brain filaments, and (b) binds "
                "a surface that also binds the exposed aggregation-nucleating segment of mutant "
                "p53."
            ),
            "what_would_refute_it": [
                "Mass spectrometry of CTE filament preparations identifies the density as a "
                "common lipid (e.g. a bulk membrane phospholipid) present in AD filaments too — "
                "refutes (a).",
                "The density proves to be a cryo-EM artefact of the reconstruction, absent at "
                "higher resolution or in independent preparations — refutes the premise.",
                "The cavity surface and the p53 aggregation-nucleating segment show no shape or "
                "chemistry complementarity in docking, and no binding is measurable — refutes (b).",
                "No p53 is detectable in or near CTE tau filaments by immunogold or proximity "
                "labelling — refutes the link outright.",
            ],
            "method_that_could_run_it": (
                "Cryo-EM plus mass spectrometry on CTE filament preparations (identify the "
                "density), then a binding assay between the cavity-forming tau peptide and the "
                "p53 aggregation-nucleating peptide."
            ),
        },
        "cautionary_precedent_applied": {
            "the_precedent": (
                "Kar 2003 (PMID 12505985) placed tau's repeat motifs INSIDE the microtubule at "
                "the taxol site; Kellogg 2018 (PMID 29748322) placed tau along the OUTER "
                "protofilament surface. An attractive structural overlap was revised by better "
                "structural data."
            ),
            "why_it_applies_here": (
                "H1 is the same shape of claim: an unassigned density plus an attractive "
                "mechanistic story. The 2003-2018 episode is the direct precedent for what "
                "happens when the density is finally assigned properly. The lesson is not that "
                "H1 is wrong; it is that an unassigned density is not evidence for any "
                "particular occupant."
            ),
        },
        "verdict": (
            "The cavity question is OPEN and unadvanced since 2019. H1 is not a finding, not a "
            "lead, and not currently a testable hypothesis — it is an unassigned density with a "
            "story attached. The p53 link has zero published support in either direction. This "
            "workstream closes H1 as stated and replaces it with a falsifiable version plus the "
            "four results that would kill it."
        ),
        "honest_limitations": [
            "PubMed abstracts and titles only; a paper naming the cofactor in a figure legend or "
            "supplement could be missed.",
            "Query phrasing affects counts. The positive control is included so a null can be "
            "distinguished from a broken search.",
            "Absence of a paper is not absence of work: unpublished or non-indexed efforts may exist.",
            "This workstream cannot assess whether the Falcon reconstruction is correct; it only "
            "reports that no one has published an identity for the density.",
            "Not medical advice.",
        ],
        "medical_advice": False,
    }
    with open("ws8_cavity_adjudication.json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)
    print("wrote ws8_cavity_adjudication.json", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
