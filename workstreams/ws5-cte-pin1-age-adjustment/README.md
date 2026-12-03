# WS5: does the CTE PIN1 decrease survive age adjustment?

**Answer: no.** 94% of the reported PIN1 decrease in CTE tissue is accounted for by donor age.

Dataset: **GSE157330** (PMID 36895005), bulk RNA-seq, prefrontal cortex BA9, HTSeq counts.
76 samples: 10 repetitive-head-injury (RHI), 13 CTE-mild, 53 CTE-severe. **No healthy controls.**

Full write-up: [`WS5-RESULT.md`](WS5-RESULT.md). Machine-readable results: [`results.json`](results.json).

## Reproduce

```bash
./run.sh
```

Requires only `python3` and `numpy`. No pandas, no scipy, no statsmodels, no R/Bioconductor.
The script downloads the two pinned GEO supplementary files, verifies their SHA256, and writes
`results.json`.

## What it does

The upstream WS3/WS4 workstreams tested PIN1 for a CTE-vs-control difference without adjusting for
donor age (`ws4-pin1-single-nucleus/analyze.py` has no age/covariate/RIN/batch handling at all).
This workstream re-tests PIN1 as an ordered stage trend and reports the same coefficient under
every covariate combination, so the reader can see exactly how much of the effect is age.

| Model | Genes q<0.05 | PIN1 beta | PIN1 p |
|---|---|---|---|
| stage only | 5,026 | -0.525 | 0.0003 |
| stage + age | **1** | -0.190 | 0.271 |
| stage + age + RIN + batch | **0** | -0.189 | 0.269 |

Age falls at -0.0193 log2 CPM per year. The CTE-severe group is 25.6 years older than the RHI
group, which predicts -0.494 against an observed unadjusted -0.525.

## What this does not claim

- It does not claim PIN1 is irrelevant to cancer. WS2's DepMap result stands independently:
  PIN1 is not a selective cancer dependency.
- It does not close the CTE question. GSE261807 is single-nucleus data that could still show a
  cell-autonomous PIN1 effect at matched age; that analysis is not included here.
- It is not medical advice and carries no clinical implication.

## Pinned inputs

| File | SHA256 |
|---|---|
| `GSE157330_all_htseq_counts_InterNERev.csv.gz` | `809a7f8b6ee1ad124bfffa218a0d4bf1eef0ee920a37ed5461fd3f9b8883e5d0` |
