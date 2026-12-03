# WS5 final: the CTE PIN1 decrease is not a PIN1-specific effect

**Date:** 2026-12-03
**Tasks:** G339:T010 (T11210)
**Datasets:** GSE157330 (bulk, 76 donors) and GSE261807 (snRNA, 28 donors)
**Code:** `ws5_gse157330_stage_trend.py`, `ws5_gse261807_pseudobulk.py`, `ws5_gse261807_globalshift.py`
**Artifacts:** `ws5_gse157330_stage_trend.json`, `ws5_gse261807_pseudobulk.json`, `ws5_gse261807_globalshift.json`

**Not medical advice. No clinical implication. This is a negative result about a research hypothesis.**

---

## Bottom line

The PIN1 decrease reported in CTE tissue does not survive either of the two corrections that a
claim like this has to survive. **Two independent datasets, two independent failure modes:**

| Dataset | Apparent effect | What kills it | Adjusted result |
|---|---|---|---|
| GSE157330 (bulk, 76 donors) | -0.525 log2, p=0.0003 | **donor age** (94% of the effect) | -0.189, p=0.269 |
| GSE261807 (snRNA, 28 donors) | -0.452 log2, p=0.022 | **global expression shift** | -0.063, p=0.714 |

There is no remaining evidence that PIN1 is specifically decreased in CTE tissue. This does not
mean PIN1 is irrelevant to cancer. It means this particular line of argument is closed.

---

## Part 1: bulk tissue, the effect is age

GSE157330, 76 donors (10 RHI, 13 CTE-mild, 53 CTE-severe). No healthy controls, so PIN1 can only
be tested as an ordered stage trend.

| Model | Genes q<0.05 | PIN1 beta | PIN1 p |
|---|---|---|---|
| stage only | 5,026 | -0.525 | 0.0003 |
| stage + age | **1** | -0.190 | 0.271 |
| stage + age + RIN + batch | **0** | -0.189 | 0.269 |

CTE-severe donors are 25.6 years older than RHI donors (74.7 vs 49.1). PIN1 falls at
-0.0193 log2 CPM per year, predicting -0.494 against an observed unadjusted -0.525. **Age alone
predicts 94% of the effect.** Adding age takes the genome-wide significant gene count from 5,026
to 1.

## Part 2: single nucleus, the effect is a global shift

GSE261807, 28 donors (11 CTE, 9 RHI, 8 Control), 10x snRNA-seq, pseudobulk per donor. The
unadjusted contrast looks real: PIN1 -0.452 log2, Welch p=0.020, permutation p=0.036.

Two diagnostics say not to trust it:

- **23.5% of 24,455 genes have p<0.05** against a 5% null. That is a genome-wide shift, not a
  PIN1 story.
- **PIN1 sits at the 11.8th percentile of decrease**: 88% of genes move more than PIN1 does.
- Control donors average 10,367 nuclei vs CTE 6,896, a 33% difference in input material.

Correcting for the shift:

| Model | PIN1 beta | PIN1 p | PIN1 percentile | Genes q<0.05 |
|---|---|---|---|---|
| unadjusted | -0.452 | 0.022 | 11.5 | 242 |
| group + global mean | -0.104 | 0.512 | 28.4 | 2 |
| group + log10(nuclei) | -0.329 | 0.142 | 16.7 | 7 |
| group + global mean + nuclei | **-0.063** | **0.714** | 37.1 | 2 |

Fully adjusted permutation p = **0.674**. And against an expression-matched null of 2,446 genes
in PIN1's baseline-expression band, PIN1 sits at the **38.6th percentile**: dead centre. Its
apparent decrease is exactly what a gene of its expression level does under this global shift.

## Why the two datasets agree

They fail differently, which is the point. Bulk tissue aggregates cell types, so a donor-age
gradient dominates. Single-nucleus tissue resolves cells but inherits a library-complexity shift
between groups. Neither failure is exotic; both are the standard reasons a candidate gene
disappears on reanalysis. Getting the same null from two different directions is stronger than
getting it twice from the same direction.

## What the upstream workstreams did

This is the part worth fixing in the repo, not just recording.

- `workstreams/ws4-pin1-single-nucleus/analyze.py` contains **no age, covariate, RIN or batch
  handling at all**. A grep for `age|covar|adjust|confound|rin|batch` returns zero matches.
- `workstreams/ws3-cte-expression-search/test_h2.py` adjusts PIN1 for a neuronal-marker score,
  which addresses cell composition, not donor age or global shift.

So the WS3/WS4 PIN1 decreases were never adjusted for either confounder. That is the defect this
workstream corrects.

## What survives

**WS2 stands, untouched.** PIN1 is not a selective cancer dependency: DepMap 26Q3, 1,361 lines,
median gene effect -0.007, 1% of lines below -0.5, median essentiality rank 58.3rd percentile.
That result never depended on the CTE thread and is unaffected by any of this.

**WS1 stands, as a cautionary result.** The tau/glioma survival signal is confounding: MAPT HR
0.538 unadjusted (p=8.87e-58) becomes HR 0.83 (p=0.096) after adjusting for IDH status, age and
cohort.

## Honest limitations

1. GSE157330 has **no healthy control group**; RHI donors are the lowest stage, not controls.
2. **GSE261807 carries no donor age field in GEO** (only tissue and group), so the snRNA contrast
   cannot be age-adjusted. The series is explicitly a young cohort, which limits but does not
   eliminate age confounding.
3. Pseudobulk discards cell-type resolution. A change confined to one cell type would be diluted.
   A cell-type-resolved test is the one analysis this workstream did not run.
4. n=19 donors for the primary snRNA contrast is small; the permutation p is the defensible
   inference.
5. Global-mean and nuclei-count covariates are proxies for library complexity, not direct
   measurements of it.

## What would reopen this

A cell-type-resolved test inside a single dataset with donor age recorded, testing PIN1 per cell
type with age and library complexity both modelled. If PIN1 is genuinely lower in CTE neurons at
matched age and matched complexity, that would overturn this. Nothing in the public data used here
supports that claim today.

---

*Every number above was produced by the three committed scripts from pinned GEO supplementary
files. SHA256 of the GSE157330 counts file: `809a7f8b6ee1ad124bfffa218a0d4bf1eef0ee920a37ed5461fd3f9b8883e5d0`.
GSE261807 archive: 5.84 GB, 168 files, 28 donor matrices.*

---

## Part 3: cell-type resolved, still null

Pseudobulk sums every nucleus, so a change confined to one cell type would be diluted. This is
the analysis that could still have rescued a cell-autonomous PIN1 effect. It does not.

Nuclei were assigned to six cell types by marker-panel score (SLC17A7/SNAP25 excitatory,
GAD1/GAD2/SLC32A1 inhibitory, AQP4/GFAP/SLC1A2 astrocyte, P2RY12/CX3CR1/CSF1R microglia,
MBP/PLP1/MOG/MAG/CLDN11 oligodendrocyte, PDGFRA/CSPG4 OPC), with a 0.05 margin requirement so
ambiguous nuclei are dropped rather than guessed. PIN1 measured within each nucleus, averaged per
donor per cell type. Donor remains the unit of replication.

| Cell type | n CTE | n Control | PIN1 diff (log2) | Welch p | Perm p | 95% CI |
|---|---|---|---|---|---|---|
| Excitatory | 11 | 8 | -0.238 | 0.474 | 0.494 | -0.89 to 0.41 |
| Inhibitory | 11 | 8 | -0.425 | 0.061 | 0.065 | -0.87 to 0.02 |
| Astrocyte | 11 | 8 | +0.090 | 0.251 | 0.288 | -0.06 to 0.24 |
| Microglia | 10 | 8 | +0.039 | 0.740 | 0.806 | -0.19 to 0.27 |
| Oligodendrocyte | 11 | 8 | +0.015 | 0.836 | 0.850 | -0.13 to 0.16 |
| OPC | 11 | 8 | +0.010 | 0.907 | 0.911 | -0.17 to 0.19 |

Nothing survives. Inhibitory neurons are the strongest at p=0.061, which against a Bonferroni
threshold of 0.0083 for six tests is not a finding. Its confidence interval still spans zero.

Composition is flat across groups, so this was not a cell-type mix shift either:

| Group | Excitatory | Inhibitory | Astrocyte | Microglia | Oligodendrocyte | OPC |
|---|---|---|---|---|---|---|
| CTE (n=11) | 0.399 | 0.108 | 0.219 | 0.038 | 0.207 | 0.027 |
| RHI (n=9) | 0.415 | 0.103 | 0.257 | 0.037 | 0.159 | 0.029 |
| Control (n=8) | 0.392 | 0.109 | 0.203 | 0.041 | 0.224 | 0.030 |

## Final verdict on the CTE PIN1 hypothesis

Three analyses, three nulls, three different reasons:

1. **Bulk tissue (GSE157330)** fails on donor age: 94% of the effect.
2. **Pseudobulk snRNA (GSE261807)** fails on global expression shift: p 0.022 to 0.714.
3. **Cell-type-resolved snRNA (GSE261807)** fails outright: no cell type reaches significance,
   and composition is unchanged.

The hypothesis that CTE tissue has specifically lower PIN1 expression is not supported by any
public data analysed here. This is a closed line of inquiry, recorded so nobody re-runs it
believing it is open.
