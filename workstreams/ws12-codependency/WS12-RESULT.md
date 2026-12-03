# WS12: co-dependency structure — portfolio or duplicate?

**Date:** 2026-12-03
**Task:** G339:T022 (T11232)
**Input:** DepMap 26Q3 Chronos gene effect (1,253 lines × 18,530 genes)
**Code:** `ws12_codependency.py`

**Not medical advice. No clinical implication.**

---

## The question this answers

If ATIC, GART, MTHFD1 and RFK are all essential in the same cell lines, then "four targets" is
really one target with four names — and a lab picking one has picked all of them. If they are
essential in **disjoint** sets of lines, they are independent opportunities and a patient-stratified
trial could choose between them.

That decides whether the candidate list is a portfolio or a duplicate. It needs only the
dependency matrix, which is why it was worth doing before chasing gated expression data.

## Method

Binary essentiality vector per gene (Chronos < −0.5), pairwise **Jaccard overlap** of the
essential-line sets, single-linkage clustering at Jaccard ≥ 0.50. The full pairwise matrix is
included in the artifact so a reader can re-cluster at any threshold.

## Validation: the purine pathway must cluster

ATIC, GART and MTHFD1 are all in de novo purine synthesis / one-carbon metabolism. If the overlap
measure captures pathway structure, they must land together. They do:

| Pair | Jaccard |
|---|---|
| ATIC–GART | **0.563** |
| ATIC–MTHFD1 | **0.531** |
| GART–MTHFD1 | **0.517** |

All three clear the 0.50 threshold and form the only cluster in the set. **The measure works.**

## The result: the list is a portfolio, not a duplicate

| | |
|---|---|
| Genes tested | 40 |
| Clusters found | **1** (ATIC, GART, MTHFD1) |
| Independent singletons | **37** |

**37 of 40 top-window genes are independent vulnerabilities.** That includes every gene the
earlier workstreams flagged as interesting:

| Gene | Singleton? |
|---|---|
| NMNAT1 | yes |
| RFK | yes |
| DPH6 | yes |
| C3orf38 | yes |
| KLF5 | yes |
| CBFB | yes |

The highest overlaps outside the purine cluster are all well below threshold:

| Pair | Jaccard |
|---|---|
| RFK–ATIC | 0.358 |
| NMNAT1–ATP1B3 | 0.327 |
| NMNAT1–ATIC | 0.327 |
| RFK–GART | 0.312 |
| NMNAT1–RFK | 0.310 |

So RFK and NMNAT1 — both haematopoietic, both nucleotide/NAD metabolism — are **not** the same
dependency. They share roughly a third of their essential-line sets, which is meaningful overlap
but far from redundancy. A lab could pursue either without automatically pursuing the other.

## The one cluster, and what it means

The purine cluster is genuinely redundant: 332 lines are essential for at least one member, 126
for all three, and **69% of the affected lines are essential for two or more**. That is what a
pathway looks like when the matrix sees it as a unit.

Practical reading: **inhibiting one purine-synthesis enzyme is unlikely to be escaped by the lines
that depend on another**, because the dependency is shared. That makes the cluster one
opportunity, not three, and it argues for picking the member with the best chemistry rather than
running three programmes.

## Honest limitations

1. **Co-dependency is not mechanism.** The same lines being sensitive does not prove the same
   pathway, though for ATIC/GART/MTHFD1 the pathway link is independently established.
2. **A pathway can show low overlap** if buffering differs by lineage, so absence of a cluster is
   weaker evidence than presence.
3. **The 0.50 threshold is a choice.** The full pairwise matrix is in the artifact precisely so
   this can be re-run at another threshold.
4. **Cell lines are not tumours.** Co-dependency in lines need not hold in patients.
5. **40 genes only.** This covers the WS11 top-window set, not the whole matrix.

## Where the chain stands

WS9 ranked selective dependencies (validated: 29/31 published recovery).
WS10 assigned each to a tissue (validated: HNF1B→kidney, RFK→haematopoietic).
WS11 scored the therapeutic window (validated: NMNAT1→AML, dispensable in normal haematopoiesis).
WS12 established which of those are independent opportunities (validated: purine pathway clusters).

Four stages, four independent validations against published biology. The output is a ranked,
tissue-assigned, window-scored, de-duplicated list of candidate vulnerabilities — which is the
form a target list takes before a lab touches it.

It is still not a cure and not a drug.

---

*Every number produced by `ws12_codependency.py` from the pinned DepMap file
(MD5 `dee72cb9293643bba795cab2c3354ef2`). Reproduce with `./run.sh`.*
