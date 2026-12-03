# WS8: the CTE filament cavity, and whether it licenses a p53 link

**Date:** 2026-12-03
**Task:** G339:T013 (T11213)
**Code:** `ws8_cavity_adjudication.py`
**Artifact:** `ws8_cavity_adjudication.json`

**Not medical advice. No clinical implication.**

---

## The question

`research/notes/cte-and-cancer.md` H1 reads:

> The non-tau molecule inside the CTE filament cavity [7] could reflect a small-molecule/lipid
> interaction surface also relevant to aggregation-prone oncoproteins such as mutant p53. **No data.**

"No data" is honest but it is not an answer. This workstream asks three answerable questions.

## Q1 — What is the current state of the cavity question?

**The density has never been identified.** Measured, with a positive control so the null means
something:

| Probe | Query | Hits |
|---|---|---|
| **Positive control** | `chronic traumatic encephalopathy tau filament structure` | **35** |
| Cavity cofactor | `CTE tau filament cavity cofactor` | **1** — Falcon 2019 itself |
| Hydrophobic fold | `CTE tau fold hydrophobic` | **1** — Falcon 2019 itself |
| Cofactor, any tauopathy | `tau filament cofactor neurodegeneration` | 4 (none about CTE) |

The positive control returns 35, so the search lane works and the nulls are meaningful.

**What Falcon 2019 actually claims** (PMID 30894745, *Nature* 568:420–423, 2.3 Å, three cases),
verbatim:

> "a different conformation of the β-helix region creates a hydrophobic cavity that is absent in tau
> filaments from the brains of patients with Alzheimer's disease. This cavity encloses an additional
> density that is not connected to tau, **which suggests that the incorporation of cofactors may have
> a role** in tau aggregation in CTE"

A real structural observation. **Not an identification.** The paper says "suggests" and "may" and
names no molecule.

**What the field moved on to instead:** sequence determinants of the fold. PMID 42990770 (2026,
~12,000 substitutions, cryo-EM, seeding assays) maps residues in the 335–363 region that bias tau
toward CTE-like aggregation — and explicitly says its assemblies "are not established to reproduce
the atomic CTE fold." PMID 42978226 is a methods review. **Seven years on, nobody has published what
sits in the cavity.**

## Q2 — Is H1 falsifiable as written?

**No.** "Could reflect" and "relevant to" name no observable. No result could count against it, which
means no result can count for it either.

**Restated so it can be killed:**

> The density in the CTE filament cavity is a specific small molecule or lipid that (a) is present in
> CTE brain but not in AD brain filaments, and (b) binds a surface that also binds the exposed
> aggregation-nucleating segment of mutant p53.

**Four results that would refute it:**

1. Mass spectrometry identifies the density as a common bulk lipid present in AD filaments too —
   refutes (a).
2. The density proves to be a reconstruction artefact, absent at higher resolution or in independent
   preparations — refutes the premise.
3. The cavity surface and the p53 nucleating segment show no shape or chemistry complementarity, and
   no binding is measurable — refutes (b).
4. No p53 detectable in or near CTE tau filaments by immunogold or proximity labelling — refutes the
   link outright.

**Method that could run it:** cryo-EM plus mass spectrometry on CTE filament preparations, then a
binding assay between the cavity-forming tau peptide and the p53 aggregation-nucleating peptide.

## Q3 — What does the mutant p53 literature actually claim?

**PMID 21445056** (Xu et al., *Nat Chem Biol* 2011;7:285–295), verbatim:

> "Aggregation of mutant p53 resulted from self-assembly of a conserved aggregation-nucleating
> sequence within the hydrophobic core of the DNA-binding domain, which becomes exposed after
> mutation. Suppressing the aggregation propensity of this sequence by mutagenesis abrogated gain of
> function"

Real mechanism, real cancer relevance. **No connection to tau, CTE, or any filament cavity.**

**PMID 40178008** (Silva et al., *J Neurochem* 2025, review) covers p53 phase separation and
amyloid-like aggregation — as a cancer field, framed alongside neurodegeneration as *parallel*
aggregation diseases, not as one shared structure.

**The direct query `p53 tau coaggregation` returns 0.** There is no published work in either
direction.

## The cautionary precedent, applied

Kar 2003 (PMID 12505985) placed tau's repeat motifs **inside** the microtubule at the taxol site.
Kellogg 2018 (PMID 29748322) placed tau along the **outer** protofilament surface. An attractive
structural overlap was revised by better structural data.

H1 is the same shape of claim: an unassigned density plus an attractive mechanistic story. The lesson
is not that H1 is wrong — it is that **an unassigned density is not evidence for any particular
occupant.**

## Verdict

**The cavity question is open and unadvanced since 2019. H1 is not a finding, not a lead, and not
currently a testable hypothesis — it is an unassigned density with a story attached.** The p53 link
has zero published support in either direction.

This workstream closes H1 as stated and replaces it with a falsifiable version plus the four results
that would kill it.

## Honest limitations

1. PubMed abstracts and titles only; a paper naming the cofactor in a figure legend or supplement
   could be missed.
2. Query phrasing affects counts — the positive control is included so a null is distinguishable from
   a broken search.
3. Absence of a paper is not absence of work: unpublished or non-indexed efforts may exist.
4. This cannot assess whether the Falcon reconstruction is correct; it reports only that no one has
   published an identity for the density.
5. Not medical advice.

---

*Every count produced by `ws8_cavity_adjudication.py` against NCBI E-utilities, stored in
`ws8_cavity_adjudication.json`. Reproduce with `./run.sh`.*
