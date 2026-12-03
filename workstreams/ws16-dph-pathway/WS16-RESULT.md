# WS16: DPH6 dependency is enriched in the lineage where an approved drug uses its pathway

**Date:** 2026-12-03
**Task:** G339:T026 (T11244)
**Input:** DepMap 26Q3 Chronos + Cell Model Passports lineage
**Code:** `ws16_dph_pathway.py`

**Not medical advice. No clinical implication. Not a treatment recommendation.**

---

## Why this is the most clinically connected result in the chain

WS13 left **DPH6** as one of two genuinely unstudied cancer dependencies. WS14 showed its
co-essentiality neighbourhood is the diphthamide biosynthesis complex (DPH1 r=0.464, DPH2 r=0.446,
DPH5 r=0.379).

Diphthamide is not an abstract pathway. It is **the mechanism of action of an FDA-approved drug**:

- **Tagraxofusp (SL-401)** is IL-3 fused to a truncated diphtheria toxin, approved for
  blastic plasmacytoid dendritic cell neoplasm (BPDCN), a CD123-positive haematological malignancy.
- The diphtheria toxin payload works by ADP-ribosylating **diphthamide on eEF2**. Without
  diphthamide, the toxin has no target.
- Published resistance runs through this pathway: *J Clin Invest* 2019 (PMID 31437130) shows
  resistant AML and BPDCN cells acquire diphthamide pathway deficiency, with **DPH1 silenced by CpG
  methylation**, and azacitidine restores DPH1 expression and drug sensitivity.

So the pathway is already drugged, in haematological malignancy, and its integrity is the
sensitivity determinant.

## The result

**DPH6 dependency is 2.37× enriched in haematopoietic/lymphoid lines.**

| | n | mean effect | fraction dependent |
|---|---|---|---|
| Haematopoietic/Lymphoid | 123 | −0.382 | **0.325** |
| All other lineages | 912 | −0.204 | **0.137** |

Welch t = −5.83, **p = 5.6e-09**.

## Why the pathway average had to be broken apart

The first version of this analysis averaged all six DPH genes into one pathway score and got a much
weaker result (mean −0.294 vs −0.245, p=0.0017). That understates the finding, and the per-gene
breakdown shows why:

| Gene | frac dependent (haem) | frac dependent (other) | ratio | p |
|---|---|---|---|---|
| **DPH6** | **0.325** | **0.137** | **2.37×** | **5.6e-09** |
| DPH5 | 0.049 | 0.031 | 1.59× | 2.1e-03 |
| DPH2 | 0.163 | 0.109 | 1.50× | 1.7e-02 |
| DPH3 | 0.854 | 0.850 | 1.00× | 2.1e-02 |
| DPH1 | 0.187 | 0.173 | 1.08× | 7.9e-02 |
| DPH7 | 0.000 | 0.008 | — | 0.86 |

**DPH3 is pan-essential** (85% dependent in *both* groups) and **DPH7 is inert** (0% in both). Those
two genes contribute nothing but noise to an average, and they were dragging the pathway score
toward the null. DPH6 is the member with a lineage-specific dependency, and it is the one WS13
flagged as unstudied.

That is a methodological point worth keeping: **a pathway average can hide the only interesting
member.**

## What this does and does not mean

**The direction matters, and it is the opposite of the resistance story.** A line that is
*dependent* on DPH6 needs an intact diphthamide pathway to survive. An intact pathway is exactly
the state in which a diphtheria-toxin payload can kill a cell. So DPH6 dependency is a candidate
**sensitivity** axis — the state where tagraxofusp-style therapy has a target — while the published
DPH1 methylation story is the **resistance** axis, where the pathway is lost.

Those are two ends of the same pathway, and they are consistent rather than contradictory.

**What this is not:** a drug target, a therapy, or a treatment recommendation. DPH6 dependency does
not make DPH6 a target — if anything, dependency on the pathway is what makes the *toxin* work.
The honest framing is that this identifies a **biomarker axis worth measuring**, not a molecule
worth inhibiting.

## Honest limitations

1. **Dependency is not toxin sensitivity.** This analysis measures CRISPR essentiality. It does not
   measure tagraxofusp response. The PRISM repurposing screen would be the direct test and was not
   available in this session.
2. **The direction argument is a hypothesis.** "Dependent ⇒ intact pathway ⇒ toxin-sensitive" is
   reasoning from mechanism, not a measured relationship in this data.
3. **BPDCN lines specifically are not identified.** CMP tissue is coarser than Oncotree; the
   haematopoietic bucket pools AML, lymphoma, myeloma and others.
4. **Peripheral Nervous System ranks slightly above haematopoietic** by mean DPH6 effect (−0.414 vs
   −0.382, n=36). The haematopoietic signal is the one with the clinical link, but it is not the
   single most dependent lineage by mean.
5. **Cell lines are not tumours.**
6. Not medical advice.

## Where the chain stands after WS16

| Stage | What it established | Validation |
|---|---|---|
| WS9 | selective dependency ranking | 29/31 published dependencies recovered |
| WS10 | lineage assignment | HNF1B→kidney, RFK→haematopoietic |
| WS11 | therapeutic window | NMNAT1→AML, dispensable in normal haematopoiesis |
| WS12 | de-duplication | purine pathway clusters 0.52–0.56 |
| WS13 | novelty audit | 2 open leads, ELMO2 already published |
| WS14 | co-essentiality | DPH6→DPH1/2/5 complex |
| WS15 | expression test | C3orf38 integrin hypothesis **refuted** |
| WS16 | clinical pathway link | DPH6 2.37× enriched in the lineage where tagraxofusp acts |

One lead (C3orf38) is down to a bare essentiality pattern. The other (DPH6) now has a mechanism,
a validated complex, a lineage enrichment, and a connection to an approved drug's mechanism of
action. That is the first time in this chain that a finding has touched something a patient could
actually be given.

---

*Every number produced by `ws16_dph_pathway.py` from the pinned DepMap file
(MD5 `dee72cb9293643bba795cab2c3354ef2`) and the CMP model list. Reproduce with `./run.sh`.*
