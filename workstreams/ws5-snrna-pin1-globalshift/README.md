# WS5 part 1: PIN1 in CTE single-nucleus RNA-seq, with global-shift correction

**Answer: no PIN1-specific effect.** The apparent decrease is a genome-wide expression shift.

Dataset: **GSE261807** (PMID 40963024), 10x snRNA-seq, dorsolateral frontal cortex.
28 donors: 11 CTE, 9 RHI, 8 Control. Pseudobulk per donor, so the unit of replication is the
donor, not the nucleus.

Full write-up covering both datasets: [`WS5-FINAL.md`](WS5-FINAL.md).

## The result

Unadjusted, PIN1 looks decreased in CTE: **-0.452 log2, Welch p=0.020, permutation p=0.036.**
Two diagnostics say not to trust it:

- **23.5% of 24,455 genes have p<0.05** against a 5% null: a genome-wide shift is present.
- **PIN1 sits at the 11.8th percentile of decrease**: 88% of genes move more than PIN1.
- Control donors average 10,367 nuclei vs CTE 6,896, a 33% difference in input material.

Correcting for the shift:

| Model | PIN1 beta | PIN1 p | PIN1 percentile | Genes q<0.05 |
|---|---|---|---|---|
| unadjusted | -0.452 | 0.022 | 11.5 | 242 |
| group + global mean | -0.104 | 0.512 | 28.4 | 2 |
| group + log10(nuclei) | -0.329 | 0.142 | 16.7 | 7 |
| group + global mean + nuclei | **-0.063** | **0.714** | 37.1 | 2 |

Fully adjusted permutation p = **0.674**. Against an expression-matched null of 2,446 genes in
PIN1's baseline-expression band, PIN1 sits at the **38.6th percentile**: dead centre. Its
apparent decrease is what a gene of its expression level does under this global shift.

## Reproduce

```bash
./run.sh
```

Requires `python3`, `numpy`, `awk`, `curl`, `tar`. No pandas, scipy, statsmodels, anndata or
scanpy. Downloads the 5.4 GB archive, extracts 28 donor matrices, aggregates each at C speed with
awk, then runs both analyses.

## What this does not claim

- **Not** that PIN1 is irrelevant to cancer. WS2's DepMap result stands independently: PIN1 is not
  a selective cancer dependency (median gene effect -0.007 across 1,361 lines, 1% below -0.5).
- **Not** a cell-type-resolved test. Pseudobulk discards cell-type resolution, so a change confined
  to one cell type would be diluted here. That is the one analysis this workstream did not run.
- **Not** age-adjusted: GSE261807 carries no donor age field in GEO (only tissue and group). The
  series is explicitly a young cohort, which limits but does not eliminate age confounding. The
  companion bulk analysis showed age explains 94% of the PIN1 decrease there.
- Not medical advice, no clinical implication.

## Inputs

| File | Detail |
|---|---|
| `GSE261807_RAW.tar` | 5.84 GB, 168 files, 28 donor matrices (cellranger-6.0.1) |
| `GSE261807_series_matrix.txt.gz` | sample metadata; no age field present |
