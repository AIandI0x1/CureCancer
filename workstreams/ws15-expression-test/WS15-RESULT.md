# WS15: independent expression test — the C3orf38 hypothesis does not survive

**Date:** 2026-12-03
**Task:** G339:T025 (T11242)
**Input:** GSE36133 CCLE gene expression (Affymetrix U133Plus2, 917 samples)
**Code:** `ws15_expression_test.py`

**Not medical advice. No clinical implication.**

---

## What this tests

WS14 proposed that **C3orf38 sits in integrin/Rac/adhesion signalling**, based on co-*essentiality*:
its DepMap dependency profile correlates with ITGAV, VCL, RAC1, PTK2, NCKAP1, TLN1 and FERMT2.

That is one data type. A hypothesis built on one measurement deserves a test on a different one.
This uses **CCLE gene expression** — a completely independent assay from the CRISPR dependency
matrix. If C3orf38 is genuinely part of that module, its *expression* should co-vary with the
module's members across cell lines.

## The controls prove the data can detect module structure

| Control pair | r |
|---|---|
| ITGAV ~ ITGB5 (same module) | **+0.691** |
| VCL ~ TLN1 (same module) | **+0.281** |
| GAPDH ~ ACTB (housekeeping pair) | +0.286 |
| C3orf38 ~ GAPDH (unrelated) | +0.009 |

The expression data has the structure needed to detect a module: two integrin subunits correlate at
+0.69, two focal-adhesion proteins at +0.28, and an unrelated pair sits at zero. **The test is
capable of finding the signal.**

## The result: the signal is not there, and it points the wrong way

| Gene | Raw r | Partial r (global-corrected) |
|---|---|---|
| TLN1 | +0.131 | +0.119 |
| ZYX | +0.007 | +0.001 |
| VCL | −0.039 | −0.053 |
| FERMT2 | −0.092 | −0.109 |
| PXN | −0.132 | −0.135 |
| ACTN1 | −0.189 | −0.201 |
| ITGB5 | −0.202 | −0.211 |
| ITGAV | −0.227 | −0.248 |
| RAC1 | −0.236 | −0.250 |
| PTK2 | −0.256 | −0.264 |
| NCKAP1 | −0.298 | −0.316 |

**2 of 11 positive. Mean partial r = −0.152, median −0.201.**

Not only is there no positive co-expression, the correlation is consistently *negative* with the
strongest module members (NCKAP1 −0.316, PTK2 −0.264, RAC1 −0.250).

## A confound I checked and ruled out

Focal-adhesion genes load negatively on global expression in this array set (ITGAV −0.235,
VCL −0.226, RAC1 −0.171) while C3orf38 barely does (−0.058). That asymmetry could manufacture a
spurious negative correlation, so I computed the **partial correlation** controlling for each
sample's global mean across all 18,926 probes.

The correction barely moves the numbers (mean −0.139 raw → −0.152 partial). **The negative
correlation is not a global-gradient artifact.** It is what the data says.

## Verdict

**The WS14 co-essentiality hypothesis is not supported by expression data, and is weakened.**

The honest reading of the two results together:

- **Co-essentiality** (dependency): C3orf38's essentiality profile resembles the focal-adhesion
  module.
- **Co-expression** (expression): C3orf38's expression does *not* resemble the module, and is
  mildly anti-correlated with it.

Those two facts are compatible, and the explanation is mundane: **co-essentiality can arise from
shared selective pressure rather than shared regulation.** Two genes can both be required in the
same cell lines for unrelated reasons — for instance if the same lineages happen to depend on both.
Co-expression is the stronger evidence of a shared module, and it is absent.

So the correct conclusion is: **C3orf38 remains an uncharacterized protein with a selective
essentiality pattern, and WS14's specific mechanistic guess does not hold up.** The gene is still
interesting — it ranks 20th of 18,530 for selective essentiality and enriches in CNS lines at
p=1.2e-09 — but the integrin/Rac story should not be repeated as if it were supported.

## What this cost and what it bought

It cost a workstream to disprove my own previous conclusion. It bought the removal of a wrong
hypothesis from the record before anyone acted on it, which is worth more than a fourth consecutive
confirmatory analysis.

## Honest limitations

1. **GSE36133 is the 2012 CCLE array set**; DepMap 26Q3 is a different vintage and assay. The two are
   not a matched pair, so some discordance is expected for reasons unrelated to biology.
2. **A gene can be co-essential without being co-expressed.** This result weakens the WS14
   hypothesis; it does not prove C3orf38 is unrelated to adhesion biology.
3. **One probe per gene.** Alternative probes could shift individual values.
4. **917 samples, not 1,036** — the series matrix carries fewer columns than the full CCLE set.
5. **Cell lines are not tumours.**
6. The negative correlation is unexplained; it may reflect lineage composition (C3orf38 is
   CNS-enriched, and CNS lines may express adhesion genes differently).

---

*Every correlation produced by `ws15_expression_test.py` from GSE36133 and the GPL15308 annotation.
Reproduce with `./run.sh`.*
