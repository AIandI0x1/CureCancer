# WS21: does the ranking replicate, and does DPH6 survive resampling?

**Date:** 2026-12-03
**Task:** G339:T031 (T11251)
**Input:** DepMap 26Q3 Chronos + Cell Model Passports lineage
**Code:** `ws21_holdout.py`, `ws21b_dph6_bootstrap.py`

**Not medical advice. No clinical implication.**

---

## Why this exists

Every downstream workstream — WS10 lineage, WS11 window, WS12 de-duplication, WS14 co-essentiality,
WS16 DPH6, WS20 two-gate — rests on the WS9 selectivity ranking. That ranking was computed **once**,
on all 1,253 lines, and validated only against published biology.

Published-biology recovery is a weak test: a method can recover famous genes and still be fitting
noise for everything else. The stronger question is whether the ranking **replicates**.

## Part 1 — the ranking replicates

Split 1,253 lines into two halves (626 + 626, seeded), compute the WS9 score independently on each,
and correlate.

| Metric | Value |
|---|---|
| Spearman across 1,898 genes scored in both halves | **+0.9279** |
| Null control (shuffled labels, 200 permutations) | mean +0.0010, p95 +0.0342, **max +0.0696** |
| Top-20 overlap | 10/20 |
| Top-60 overlap | **36/60** (chance 1.9 → **19× chance**) |
| Top-200 overlap | 136/200 |

**The observed correlation is 13× the null maximum.** The ranking is measuring something stable, not
noise.

## Part 2 — but the specific leads are not equally stable

Aggregate replication can hide per-gene instability, and the whole downstream chain rests on
specific named genes. So each lead was checked in both halves:

| Gene | Rank half A | Rank half B | Swing | In top 60 both? |
|---|---|---|---|---|
| **NMNAT1** | 1 | 2 | 1 | **YES** |
| **KLF5** | 3 | 1 | 2 | **YES** |
| **ELMO2** | 5 | 3 | 2 | **YES** |
| **ATP1B3** | 8 | 8 | 0 | **YES** |
| **CBFB** | 2 | 18 | 16 | **YES** |
| **MTHFD1** | 21 | 20 | 1 | **YES** |
| **C3orf38** | 22 | 22 | 0 | **YES** |
| **DPH6** | 67 | 87 | 20 | **NO** |
| **ATIC** | 100 | 32 | 68 | **NO** |
| **GART** | 95 | 33 | 62 | **NO** |
| **RFK** | 129 | 13 | 116 | **NO** |

**This is the finding that matters, and it cuts against my own headline lead.**

**DPH6 never enters the top 60 in either half.** It ranks 67 and 87. Its position in the full-data
top 60 was a boundary effect, not a stable feature. RFK is worse: 129 in one half, 13 in the other —
a 116-rank swing. ATIC and GART swing 68 and 62 places.

C3orf38, by contrast, lands at rank 22 in **both** halves. The gene whose mechanism I retracted in
WS15 is the one whose *ranking* is rock solid.

## Part 3 — but DPH6's real evidence survives

DPH6's headline number never came from its WS9 rank. It came from **WS16**: a 2.37× enrichment of
DPH6 dependency in haematopoietic lines at p=5.6e-09. That is a different statistic on a different
contrast, and it had never been resampled.

2,000 bootstrap resamples of the lines:

| | Value |
|---|---|
| Observed ratio | 2.37× (fh 0.325 vs fo 0.137) |
| Bootstrap mean | **2.38×** |
| 95% CI | **[1.70, 3.13]** |
| Resamples with p < 0.05 | **2000/2000** |
| Resamples with ratio > 1 | **2000/2000** |

**The enrichment is stable.** The interval excludes 1.0 by a wide margin and every single resample
was significant.

## What this changes

**The WS9 rank of DPH6 should not be cited.** It is not a stable position; it is a boundary effect
that moved 20 places between halves. Any future write-up that says "DPH6 is in the top 60 selective
dependencies" is overstating a number that does not replicate.

**The WS16 enrichment should be cited instead**, and now with a bootstrap interval: 2.37×, 95% CI
[1.70, 3.13], stable across 2,000 resamples.

That is a narrower claim than the chain was making, and it is the one the data supports.

## Honest limitations

1. **Halves share the same underlying biology**, so replication is partly expected; the null control
   is what separates real structure from chance.
2. **Splitting halves the power** of each score, so replication here is a lower bound on the
   full-data ranking's stability — a gene failing in halves might pass on full data. DPH6's 67/87
   is evidence of instability, not proof of absence.
3. **Spearman across all genes is dominated by the mass of low-scoring genes**; the top-N overlap is
   the metric that matters for a candidate list, and it is reported separately.
4. **This tests stability, not correctness.** A stably wrong ranking would replicate perfectly.
5. **The bootstrap resamples lines**, so it measures sensitivity to panel composition, not to batch
   or assay variation.
6. **The fraction-dependent contrast is coarse**; a continuous effect-size contrast could be more
   powerful.
7. Cell lines are not tumours.

## What a lab should take from this

If you are going to act on one gene from this chain, **C3orf38 has the most stable ranking** (rank 22
in both halves) and **DPH6 has the most stable effect** (2.37×, CI [1.70, 3.13]). Neither has a
validated mechanism: C3orf38's was retracted in WS15, DPH6's failed its drug proxy in WS17.

---

*Every number produced by the two committed scripts from the pinned DepMap file
(MD5 `dee72cb9293643bba795cab2c3354ef2`) and the CMP model list. Reproduce with `./run.sh`.*
