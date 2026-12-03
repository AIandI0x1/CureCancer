# WS22: is the DPH6 enrichment specific, or is it the whole pathway?

**Date:** 2026-12-03
**Task:** G339:T033 (T11255)
**Input:** DepMap 26Q3 Chronos + Cell Model Passports lineage
**Code:** `ws22_dph6_specificity.py`

**Not medical advice. No clinical implication.**

---

## Why this exists

WS16 found DPH6 dependency **2.37×** enriched in haematopoietic lines (p=5.6e-09), and WS21 bootstrapped it as stable (95% CI [1.70, 3.13], 2000/2000 resamples).

But the per-gene table also showed **DPH5 at 1.59×** (p=2.1e-03) and **DPH2 at 1.50×** (p=1.7e-02). If the whole diphthamide pathway trends up together, then "DPH6 is enriched" is really "the diphthamide pathway is enriched" and DPH6 is just the member with the most statistical power.

That distinction changes what the finding means:

- **Pathway-level**: haematopoietic lines need diphthamide. Consistent with the tagraxofusp mechanism, but says nothing about DPH6 specifically.
- **Gene-level**: DPH6 has a dependency beyond its pathway neighbours. A genuinely DPH6-specific observation.

## The test

1. Correlate DPH6 with each other DPH member across 1,035 lines.
2. Test whether DPH6's haematopoietic effect **survives adjusting for the mean of the other five**.
3. Compare effect sizes per gene.

## Result: DPH6 is specific

**DPH6 does move with its neighbours**, but not overwhelmingly:

| Partner | r with DPH6 |
|---|---|
| DPH1 | +0.469 |
| DPH2 | +0.434 |
| DPH5 | +0.369 |
| DPH3 | +0.177 |
| DPH7 | +0.066 |

**And the effect survives controlling for them:**

| Model | Coefficient | t | p |
|---|---|---|---|
| DPH6 ~ haem (unadjusted) | −0.1786 | −6.71 | 2.0e-11 |
| DPH6 ~ haem + pathway mean | **−0.1608** | **−6.83** | **8.7e-12** |

**90% of the effect is retained.** The pathway mean absorbs almost nothing.

**Per-gene effect sizes, haematopoietic vs other:**

| Gene | Difference | t | p |
|---|---|---|---|
| **DPH6** | **−0.1786** | **−5.83** | **5.6e-09** |
| DPH5 | −0.0757 | −3.07 | 2.1e-03 |
| DPH2 | −0.0555 | −2.39 | 1.7e-02 |
| DPH1 | −0.0430 | −1.75 | 7.9e-02 |
| DPH7 | −0.0031 | −0.18 | 0.86 |
| DPH3 | **+0.0650** | +2.31 | 2.1e-02 |

**DPH6's effect is 2.4× larger than DPH5's**, the next strongest. And DPH3 goes the *opposite* direction — it is pan-essential (85% dependent everywhere) and slightly *more* dependent outside haematopoietic lines.

## Verdict

**DPH6-SPECIFIC.** The haematopoietic enrichment survives adjusting for the rest of the diphthamide pathway, so DPH6 carries signal beyond its neighbours. The finding is not merely "the pathway is enriched."

This strengthens the one lead the chain has. It does **not** validate a mechanism — that remains untested, and WS17's drug-sensitivity proxy failed.

## What this changes in the record

WS16's claim can now be stated more precisely: **DPH6 dependency is 2.37× enriched in haematopoietic lines (95% CI [1.70, 3.13]), and 90% of that effect survives controlling for the other five diphthamide-pathway genes.** That is a gene-level finding, not a pathway-level one.

## Honest limitations

1. **Adjusting for the pathway mean is a crude control.** The members are not independent measurements, and a mean of correlated variables is an imperfect confounder.
2. **Correlation between pathway members can arise from shared lineage effects** rather than shared mechanism, which would make the adjustment conservative in either direction.
3. **A pathway-level finding would still be consistent** with the tagraxofusp mechanism; it would simply be a broader claim than a gene-level one.
4. **DPH3's opposite direction is unexplained.** It is pan-essential, so its signal is dominated by a different phenomenon.
5. Cell lines are not tumours.
6. Not medical advice.

---

*Every number produced by `ws22_dph6_specificity.py` from the pinned DepMap file
(MD5 `dee72cb9293643bba795cab2c3354ef2`) and the CMP model list. Reproduce with `./run.sh`.*
