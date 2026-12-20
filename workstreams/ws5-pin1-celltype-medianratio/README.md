# WS5 part 2 — cell-type-resolved PIN1 reanalysis of GSE261807 (median-ratio + matched nulls)

Task T11210 (G339:T010). Supersedes the per-cell-type numbers in
`workstreams/ws5-snrna-pin1-globalshift/results_celltype.json`, which used a raw
library-offset negative binomial and had no expression-matched null and no BH.

## Question

WS4 reported a PIN1 decrease in CTE single-nucleus RNA-seq (GSE261807) and WS5 part 1
reported it as a global expression shift. Neither tested PIN1 against a **matched null**
nor normalised with **median-ratio size factors**. Does a cell-type-specific PIN1
decrease survive both?

## Data

| Accession | File | SHA256 (pinned) | Access |
|---|---|---|---|
| GSE261807 | `GSE261807_RAW.tar` | `8678049850934a38bc80c1d5b627af844b4908be3a1a1fdd58863ecb8f8a3a0d` | open |
| GSE261807 | `GSE261807_series_matrix.txt.gz` | `dfa509c7b2882ccfba8b71e558fa11406dd56b0a6cf5adc1d8bf7b9e154fb5cc` | open |
| GSE157330 | `GSE157330_counts.csv.gz` | `809a7f8b6ee1ad124bfffa218a0d4bf1eef0ee920a37ed5461fd3f9b8883e5d0` | open |
| GSE157330 | `GSE157330_series_matrix.txt.gz` | `3959d9aa29d4711f353e81c7b1044b34c97128bb072805b0e8cbf92fc187f24e` | open |

GEO FTP: `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE261nnn/GSE261807/suppl/` and
`https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157330/suppl/`.
GSE261807: 28 donors (11 CTE / 9 RHI / 8 Control), PMID 40963024.
GSE157330: 76 donors (10 RHI / 13 CTE-mild / 53 CTE-severe), PMID 36895005.

## Code

- `ws5_t11210_celltype_pseudobulk.py` — donor x cell-type pseudobulk from the 10x matrices
  (WS4 marker z-score assignment; donor x cell type kept if >= 50 nuclei).
- `ws5_t11210_celltype_medianratio.py` — median-ratio size factors per cell type, qpois
  test, expression+dispersion-matched null, 10,000-permutation donor-label test, BH.
- `ws5_gse157330_stage_trend.py` — ordered-stage GLM with age, RIN and sequencing batch.
- `run.sh` — verifies the pinned SHA256s, then runs all three.

## Reproduce

```bash
DATA_DIR=/path/to/geo_files ./workstreams/ws5-pin1-celltype-medianratio/run.sh /tmp/out
```

Requires `python3` + `numpy` only. `DATA_DIR` must contain the four pinned files above
(or `run.sh` will fetch them from GEO FTP). It fails closed on any SHA256 mismatch.
The command writes `/tmp/out/ws5_t11210_results.json`; the committed copy is `results.json`
(sha256 `13e5f061a7c8a472a2e6daf5ac80a7b9e32406270f843abb21ca2e80693b8611`), and the
committed run log is `run.log`.

## Result — GSE261807, CTE vs Control, donor-level

Median-ratio size factors per cell type; log2RR is the CTE-minus-Control difference in
median-ratio-normalised log2CPM. `qpois p` is the negative-binomial tail test on the
median-ratio offset. `matched-null p` is the two-sided rank of PIN1 among genes in the
same baseline-expression decile with across-donor SD within 0.5x-2x of PIN1. BH q is
computed across the 5 cell types, separately per p-value family.

| Cell type | log2RR | qpois p | BH q (qpois) | perm p | BH q (perm) | matched-null p | BH q (null) | n CTE | n Control |
|---|---|---|---|---|---|---|---|---|---|
| Excitatory | -0.243 | 0.0604 | 0.0755 | 0.177 | 0.177 | 0.326 | 0.326 | 11 | 8 |
| Inhibitory | -0.315 | 0.00247 | 0.00550 | 0.140 | 0.175 | 0.280 | 0.326 | 11 | 8 |
| Astrocyte | -0.364 | 0.165 | 0.165 | 0.109 | 0.175 | 0.239 | 0.326 | 11 | 8 |
| Microglia | -0.583 | 0.000615 | 0.00308 | 0.0245 | 0.0682 | 0.0777 | 0.231 | 9 | 8 |
| Oligodendrocyte | -0.551 | 0.00330 | 0.00550 | 0.0273 | 0.0682 | 0.0923 | 0.231 | 10 | 8 |

Every number in this table is in `results.json` under
`gse261807_celltype_medianratio.<CellType>`.

**Reading.** The qpois p is significant in Inhibitory, Microglia and Oligodendrocyte after
BH, but **the matched-null p is not significant in any of the five cell types** (smallest
0.0777, Microglia) and **the donor-label permutation p is not significant after BH in any
of the five** (smallest BH q 0.0682). PIN1 sits at the 6.5th percentile of most-decreased
genes in Microglia and the 7.4th in Oligodendrocyte, but among genes of the same
expression and dispersion the rank is not extreme. So a cell-type-specific PIN1 decrease
is **not** established by this analysis.

## Result — GSE157330 ordered-stage GLM (directional replication only)

**GSE157330 has no healthy control group.** RHI is the lowest stage, not a control. This
is a directional replication of the WS3/WS4 direction, not a case-control test.

Model: `stage + age + rin + batch` (ordered stage 0/1/2 = RHI / CTE-mild / CTE-severe),
76 samples, 69 dof, 20,635 genes.

| Term | Coefficient |
|---|---|
| stage | -0.1888 (95% CI -0.5233 to 0.1458), p=0.2688, BH q=0.6538, permutation p=0.1795 |
| age | -0.01929 |
| rin | 0.1676 |
| batch_B2 | -0.2555 |
| batch_B3 | -0.1067 |
| batch_B4 | 0.02197 |
| intercept | 7.491 |

n per stage: 10 RHI / 13 CTE-mild / 53 CTE-severe. GEO's Series_overall_design says
"56 CTE severe", but GEO lists 76 sample ids and the deposited series matrix and counts
carry 53 severe-CTE samples; the analysis uses the measured 10/13/53.

## What this does NOT show

- **No cell-type-specific PIN1 decrease is established.** The matched-null and
  permutation tests are null in all five cell types.
- **No age adjustment in GSE261807.** Donor age is not available in the GSE261807 series
  matrix, so the CTE-vs-Control contrast here is **not** age-adjusted. The GSE157330
  analysis shows age accounts for 94% of the unadjusted bulk effect, so an unadjusted
  snRNA contrast cannot separate disease from age.
- **No causal claim, no clinical implication, not medical advice.**
- **Composition is not fully controlled.** The marker-rule assignment is a z-score rule,
  not a reference-based deconvolution; a donor whose nuclei shift assignment can move a
  cell-type mean.
- **GSE157330 is bulk tissue** and stage is confounded with AT8 tau burden by construction.
