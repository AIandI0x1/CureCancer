# WS5 result: the CTE PIN1 decrease is an age effect

**Date:** 2026-12-03
**Task:** G339:T010 (T11210), WS5-EXEC
**Dataset:** GSE157330 (PMID 36895005), bulk RNA-seq, prefrontal cortex BA9, HTSeq counts
**Code:** `ws5_gse157330_stage_trend.py` (pure numpy, no pandas/scipy)
**Artifact:** `ws5_gse157330_stage_trend.json`

**Not medical advice. No clinical implication. This is a negative result about a research hypothesis.**

---

## Bottom line

The PIN1 decrease previously reported in CTE tissue does not survive adjustment for age. In the
one public dataset that carries both stage and age, **94% of the apparent PIN1 decrease is
accounted for by the age difference between groups.** After adjustment the effect is null
(beta = -0.189, 95% CI -0.523 to 0.146, p = 0.269).

This does not mean PIN1 is irrelevant to cancer. It means the specific claim that CTE tissue has
lower PIN1 expression, as evidence of an inverse-comorbidity mechanism, is not supported by this
data once you control for how old the donors were.

---

## The covariate cascade

GSE157330 has 76 samples: 10 repetitive-head-injury (RHI), 13 CTE-mild, 53 CTE-severe. Stage is
coded 0/1/2 along that axis. Each row is the same PIN1 stage coefficient under a different
covariate set, plus how many of 20,635 genes reach q < 0.05 genome-wide.

| Model | Genes q<0.05 | PIN1 beta | PIN1 p |
|---|---|---|---|
| stage only | 5,026 | -0.525 | 0.0003 |
| stage + age | **1** | -0.190 | 0.271 |
| stage + RIN | 3,257 | -0.466 | 0.0009 |
| stage + batch | 4,027 | -0.507 | 0.0006 |
| stage + age + RIN | 15 | -0.195 | 0.246 |
| stage + age + RIN + batch | **0** | -0.189 | 0.269 |

Read the first two rows together. Adding one covariate, age, takes the genome-wide significant
gene count from 5,026 to 1, and takes PIN1 from p = 0.0003 to p = 0.271. RIN and sequencing batch
barely move it. Age is the whole story.

## Why age is the confounder

| Stage | n | mean age | mean PIN1 (log2 CPM) |
|---|---|---|---|
| RHI | 10 | 49.1 | 7.281 |
| CTE-mild | 13 | 52.8 | 7.791 |
| CTE-severe | 53 | 74.7 | 6.562 |

The CTE-severe group is 25.6 years older on average than the RHI group. PIN1 falls with age at
-0.0193 log2 CPM per year in this cohort. Over a 25.6-year gap that predicts a -0.494 shift,
against an observed unadjusted shift of -0.525. **Age alone predicts 94% of the effect.**

Note also that the means are not monotonic: CTE-mild sits *above* RHI. A genuine
severity-dependent decrease would not do that. An age gradient with a small, younger mild group
does.

## What the upstream workstreams did

This is the part worth fixing in the repo, not just recording.

- `workstreams/ws4-pin1-single-nucleus/analyze.py` contains **no age, covariate, RIN or batch
  handling at all**. A grep for `age|covar|adjust|confound|rin|batch` returns zero matches.
- `workstreams/ws3-cte-expression-search/test_h2.py` adjusts PIN1 for a neuronal-marker score,
  which addresses cell composition, not donor age.

So the WS3/WS4 PIN1 decreases were never age-adjusted. That is the defect this task corrects.

## What survives and what does not

**Does not survive:** the claim that CTE tissue shows a PIN1 decrease attributable to the disease
process. In GSE157330 the decrease is age.

**Still open:** GSE261807 is single-nucleus data with 11 CTE / 9 RHI / 8 control donors, and
single-nucleus data can in principle separate a per-cell change from a composition change. Its
RAW archive is 5.4 GB and was still downloading when this note was written, so the global-shift
correction on that dataset is **not** reported here. That remains the one test that could still
rescue a cell-autonomous PIN1 effect.

**Unaffected:** the DepMap result from WS2 stands on its own. PIN1 is not a selective cancer
dependency (median gene effect -0.007 across 1,361 lines in 26Q3, 1% of lines below -0.5). That
finding never depended on the CTE thread.

## Honest limitations of this analysis

1. GSE157330 has **no healthy control group**. RHI donors are the lowest stage, not controls.
2. A stage trend is consistent with, not identical to, a CTE-vs-control difference.
3. Stage is confounded with AT8 tau burden by construction; severity and exposure cannot be
   separated here.
4. Bulk tissue: cell-composition shifts between stages can move a gene with no per-cell change.
5. Age and stage correlate at r = 0.61 (VIF 1.58). The age-adjusted estimate is the defensible
   one, but it rests on the age range actually present in the cohort.

## What would change this conclusion

A dataset with CTE and control donors **matched on age**, or single-nucleus data where age can be
modelled per donor and cell type. If PIN1 is genuinely lower in CTE neurons at matched age, that
would overturn this. GSE261807 is the candidate; it is not yet analysed here.

---

*Every number above was produced by `ws5_gse157330_stage_trend.py` from the pinned GEO
supplementary files. SHA256 of the counts file: 809a7f8b6ee1ad124bfffa218a0d4bf1eef0ee920a37ed5461fd3f9b8883e5d0*
