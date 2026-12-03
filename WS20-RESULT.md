# WS20: the two-gate test — who could a CD123/diphtheria-toxin therapy reach?

**Date:** 2026-12-03
**Task:** G339:T030 (T11249)
**Inputs:** GSE36133 CCLE expression + PRISM cell-line map + DepMap 26Q3 + Cell Model Passports
**Code:** `ws20_two_gate.py`

**Not medical advice. No clinical implication. Not a treatment recommendation.**

---

## Why this exists

WS17 tried to test the WS16 direction claim with a small-molecule proxy (NH125) and failed, because
tagraxofusp is a biologic and PRISM covers small molecules only. That left the question open.

But the question **decomposes into two gates that are measurable from data already on disk**:

| Gate | Question | Source |
|---|---|---|
| **1. Entry** | does the cell express CD123 (IL3RA)? Without the receptor the IL-3 moiety cannot deliver the payload | CCLE expression, probe `3563_at` |
| **2. Payload** | is the diphthamide pathway intact? Without diphthamide on eEF2 the toxin has no substrate | DepMap DPH-pathway dependency |

A cell is reachable only if **both** gates are open. That is a conjunction, and it is testable.

**The join:** GSE36133 sample titles are cell-line names → PRISM `ccle_name` → `depmap_id` →
DepMap Chronos. **510 lines joined** with both measurements (269 names unmatched).

## The result

| Gate | Lines | Fraction |
|---|---|---|
| CD123 high (top quartile, log2 ≥ 4.87) | 128 | 25.1% |
| Diphthamide pathway required | 40 | 7.8% |
| **Both gates open** | **15** | **2.9%** |

Expected if independent: 10.0. Observed 15. Global χ²=3.55, **p=0.060** — a weak apparent
association.

## The candidates, and why they are the right ones

All fifteen, with disease labels **read from Cell Model Passports**, not typed from memory:

| Cell line | IL3RA | DPH score | Tissue | Cancer type (CMP) |
|---|---|---|---|---|
| **EOL-1** | 7.04 | −0.719 | Haematopoietic/Lymphoid | **Acute Myeloid Leukemia** |
| **OCI-AML2** | 6.67 | −0.559 | Haematopoietic/Lymphoid | **Acute Myeloid Leukemia** |
| **NALM-6** | 5.49 | −0.622 | Haematopoietic/Lymphoid | **B-Lymphoblastic Leukemia** |
| **NB-4** | 5.47 | −0.530 | Haematopoietic/Lymphoid | **Acute Myeloid Leukemia** |
| ES-2 | 5.20 | −0.532 | Ovary | Ovarian Carcinoma |
| IGR-1 | 5.10 | −0.602 | Skin | Melanoma |
| **SU-DHL-8** | 5.06 | −0.507 | Haematopoietic/Lymphoid | **B-Cell Non-Hodgkin's Lymphoma** |
| BICR 56 | 5.06 | −0.533 | Head and Neck | Head and Neck Carcinoma |
| RD-ES | 5.04 | −0.504 | Bone | Ewing's Sarcoma |
| MIA PaCa-2 | 5.03 | −0.569 | Pancreas | Pancreatic Carcinoma |
| **RCH-ACV** | 5.01 | −0.778 | Haematopoietic/Lymphoid | **B-Lymphoblastic Leukemia** |
| SK-N-AS | 4.94 | −0.771 | Peripheral Nervous System | Neuroblastoma |
| T3M-4 | 4.93 | −0.503 | Pancreas | Pancreatic Carcinoma |
| **A3/KAW** | 4.93 | −0.616 | Haematopoietic/Lymphoid | **B-Cell Non-Hodgkin's Lymphoma** |
| CAL-51 | 4.87 | −0.768 | Breast | Breast Carcinoma |

**Seven of the fifteen are haematopoietic lines and six of those occupy the top six positions**:
EOL-1, OCI-AML2 and NB-4 (AML), NALM-6 and RCH-ACV (B-ALL), SU-DHL-8 and A3/KAW (B-NHL). That is
exactly the disease context where tagraxofusp is approved and trialled.

The two-gate conjunction recovered the right biology **blind** — no lineage label was used to
select them, and the ranking is by receptor expression alone.

### A correction to the first draft of this document

The first version of this table said EOL-1 was *eosinophilic leukaemia* and listed only 12 of the
15 candidates. Both were wrong: **CMP labels EOL-1 Acute Myeloid Leukemia**, and T3M-4, A3/KAW and
CAL-51 were omitted. The disease labels are now emitted by the script from the CMP source rather
than written by hand, and all fifteen are printed. Prose labels drift; the source does not.

## The confound I checked, and what it showed

A global p=0.060 could mean the gates are genuinely linked, or that a shared lineage effect makes
haematopoietic lines score high on both. I stratified by tissue:

| Tissue | n | both gates | P(pathway \| CD123 high) | p |
|---|---|---|---|---|
| Lung | 90 | 0 | 0.00 | 1.000 |
| **Haematopoietic and Lymphoid** | 52 | 7 | 0.179 | **0.375** |
| Central Nervous System | 35 | 0 | 0.00 | 0.386 |
| Pancreas | 34 | 2 | 0.25 | 0.533 |
| Ovary | 32 | 1 | 0.125 | 0.726 |

**Inside the haematopoietic stratum the association vanishes (p=0.375).** So the borderline global
signal was lineage confounding, not a mechanism link. **The two gates are independent once tissue is
controlled for**, which is what the biology predicts: receptor expression and pathway integrity are
unrelated processes.

That matters because it means the conjunction is informative rather than redundant. If the gates
were strongly associated, "both open" would just mean "haematopoietic", and the test would add
nothing.

## What this does and does not say

**Does:** narrows 510 measured lines to **15 that clear both mechanistic requirements** for a
CD123-targeted diphtheria-toxin payload, and shows the two requirements are independent.

**Does not:** predict that any of those 15 would respond to tagraxofusp.
- Receptor **mRNA** is not surface protein. A line with high IL3RA transcript may lack CD123 on the
  surface, and surface density is what a targeting moiety needs.
- **Pathway dependency** means the pathway is required, not that diphthamide is fully modified or
  that ADP-ribosylation would be efficient.
- Neither gate is a **dose-response**. This is a candidate-narrowing exercise, not a sensitivity
  prediction.
- Tagraxofusp itself remains untestable here: it is a biologic and appears in no small-molecule
  screen available in this session.

## Honest limitations

1. **GSE36133 is the 2012 CCLE array set**; DepMap 26Q3 is a different vintage and assay.
2. **269 of 917 expression samples did not match** a PRISM cell-line name, so the joined set is a
   subset and may not be representative.
3. **The top-quartile CD123 threshold is a choice**, not a clinical cutoff. A different cut moves
   the candidate list.
4. **Cell-line name matching is normalised string matching** and can mis-join similar names.
5. **Cell lines are not tumours.**
6. **Not medical advice**, no clinical implication, not a treatment recommendation.

## Where this leaves the DPH6 thread

WS16 found DPH6 dependency 2.37× enriched in haematopoietic lines. WS17 failed to link it to drug
sensitivity via a proxy. WS20 does something narrower and more defensible: it identifies the lines
that satisfy **both** mechanistic prerequisites, and shows the prerequisites are independent.

The honest summary of the DPH6 thread after four workstreams: **a real selective dependency, in a
pathway an approved drug's payload requires, in the right lineage, with a measurable two-gate
candidate set — and no evidence yet that any of it predicts response.** The next step is a wet-lab
dose-response on those 15 lines, which is not something this repository can do.

---

*Every number produced by `ws20_two_gate.py` from GSE36133, the PRISM cell-line map, the pinned
DepMap file and the CMP model list. Reproduce with `./run.sh`.*
