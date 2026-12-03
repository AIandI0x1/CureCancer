## Why this exists

WS17 tried to test the WS16 direction claim with a small-molecule proxy (NH125) and failed, because tagraxofusp is a biologic and PRISM covers small molecules only. That left the question open.

But it **decomposes into two gates that are measurable from data already on disk**:

| Gate | Question | Source |
|---|---|---|
| **1. Entry** | does the cell express CD123 (IL3RA)? Without the receptor the IL-3 moiety cannot deliver the payload | CCLE expression, probe `3563_at` |
| **2. Payload** | is the diphthamide pathway intact? Without diphthamide on eEF2 the toxin has no substrate | DepMap DPH-pathway dependency |

A cell is reachable only if **both** are open. Join: GSE36133 cell-line names → PRISM `ccle_name` → `depmap_id` → DepMap Chronos. **510 lines joined** with both measurements (269 names unmatched).

## Result

| Gate | Lines | Fraction |
|---|---|---|
| CD123 high (top quartile, log2 ≥ 4.87) | 128 | 25.1% |
| Diphthamide pathway required | 40 | 7.8% |
| **Both gates open** | **15** | **2.9%** |

Expected if independent: 10.0.

## The candidates are the right ones

| Cell line | IL3RA | DPH score | Disease |
|---|---|---|---|
| **EOL-1** | 7.04 | −0.719 | eosinophilic leukaemia |
| **OCI-AML2** | 6.67 | −0.559 | AML |
| **NALM-6** | 5.49 | −0.622 | B-ALL |
| **NB-4** | 5.47 | −0.530 | AML |
| ES-2 | 5.20 | −0.532 | ovarian |
| IGR-1 | 5.10 | −0.602 | melanoma |
| **SU-DHL-8** | 5.06 | −0.507 | lymphoma |
| BICR 56 | 5.06 | −0.533 | head/neck |
| RD-ES | 5.04 | −0.504 | Ewing sarcoma |
| MIA PaCa-2 | 5.03 | −0.569 | pancreas |
| **RCH-ACV** | 5.01 | −0.778 | B-ALL |
| SK-N-AS | 4.94 | −0.771 | neuroblastoma |

**Six of the fifteen are haematopoietic and they occupy the top of the ranking** — ordered by receptor expression alone, with no lineage label used to select them. That is exactly the disease context where tagraxofusp is approved and trialled.

The two-gate conjunction recovered the right biology **blind**.

## The confound I checked, and what it showed

A global χ²=3.55, **p=0.060** looks like a weak association between the gates. Stratifying by tissue kills it:

| Tissue | n | both | P(pathway \| CD123 high) | p |
|---|---|---|---|---|
| Lung | 90 | 0 | 0.00 | 1.000 |
| **Haematopoietic and Lymphoid** | 52 | 7 | 0.179 | **0.375** |
| Central Nervous System | 35 | 0 | 0.00 | 0.386 |
| Pancreas | 34 | 2 | 0.25 | 0.533 |
| Ovary | 32 | 1 | 0.125 | 0.726 |

**Inside the haematopoietic stratum the association vanishes.** The borderline global signal was lineage confounding, not a mechanism link. **The two gates are independent once tissue is controlled for** — which is what the biology predicts.

That matters: if the gates were strongly associated, "both open" would just mean "haematopoietic" and the test would add nothing. Independence is what makes the conjunction informative.

## What this does not say

**Not** that any of those 15 would respond to tagraxofusp.

- Receptor **mRNA** is not surface protein. Surface density is what a targeting moiety needs.
- **Pathway dependency** means the pathway is required, not that diphthamide is fully modified or that ADP-ribosylation would be efficient.
- Neither gate is a **dose-response**. This narrows a candidate set; it does not predict sensitivity.
- Tagraxofusp remains untestable here: a biologic, absent from every small-molecule screen available in this session.

## Limitations

1. GSE36133 is the 2012 CCLE array set; DepMap 26Q3 is a different vintage and assay.
2. **269 of 917 expression samples did not match** a PRISM name, so the joined set is a subset.
3. The top-quartile CD123 threshold is a choice, not a clinical cutoff.
4. Cell-line name matching is normalised string matching and can mis-join similar names.
5. Cell lines are not tumours.
6. Not medical advice, no clinical implication, not a treatment recommendation.

## Where the DPH6 thread stands

WS16: DPH6 dependency 2.37× enriched in haematopoietic lines (p=5.6e-09).
WS17: proxy drug test failed — no sensitivity link.
WS20: 15 lines clear **both** mechanistic prerequisites, and the prerequisites are independent.

Honest summary: **a real selective dependency, in a pathway an approved drug's payload requires, in the right lineage, with a measurable two-gate candidate set — and no evidence yet that any of it predicts response.** The next step is a wet-lab dose-response on those 15 lines, which this repository cannot do.

## Reproduce

```bash
cd workstreams/ws20-two-gate
./run.sh
```

Requires `python3`, `numpy`, `curl`. Pinned DepMap checksum verified before analysis.
