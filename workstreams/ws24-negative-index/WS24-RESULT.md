# WS24: a negative-results index for cancer trials

**Date:** 2026-12-04
**Task:** G339:T036 (T11288)
**Code:** `ws24_negative_index.py`
**Artifact:** `ws24_negative_index.json`

**Not medical advice. No clinical implication.**

---

## Why this exists

Twenty-five workstreams in this repo tried to find a novel cancer target from public data and
produced a well-audited null result. The reason is structural: **the bottleneck is not hypothesis
generation.** DepMap alone yields thousands of "selective dependencies" per lineage. The scarce
resource is knowing which hypotheses are already known, already tested, or **already failed**.

That knowledge exists but is not indexed. Terminated trials are under-published, negative results sit
in supplements, and discontinued programmes vanish. Every generation re-tests the same dead ends.

ClinicalTrials.gov records *why* a trial stopped, in a free-text field (`statusModule.whyStopped`).
Nobody aggregates it. This does.

## What it found

**600 stopped cancer trials** (TERMINATED 412, WITHDRAWN 165, SUSPENDED 23). **89.0% carry a stated
reason.**

| Stop reason | n | % |
|---|---|---|
| **accrual** | **195** | **32.5%** |
| funding_or_sponsor | 103 | 17.2% |
| not_stated | 66 | 11.0% |
| unclassified | 64 | 10.7% |
| safety_or_toxicity | 36 | 6.0% |
| **efficacy_or_futility** | **34** | **5.7%** |
| pi_or_site_departure | 20 | 3.3% |
| regulatory_or_irb | 17 | 2.8% |
| design_or_protocol | 15 | 2.5% |
| programme_discontinued | 14 | 2.3% |
| supply_or_logistics | 14 | 2.3% |
| administrative_unspecified | 13 | 2.2% |
| compliance_or_interest | 6 | 1.0% |
| interim_result_other | 2 | 0.3% |
| dosing_or_schedule | 1 | 0.2% |

## The finding that matters

**Cancer trials overwhelmingly stop for operational reasons, not because the biology failed.**

Accrual (32.5%) plus funding (17.2%) plus site/PI departure (3.3%) plus logistics (2.3%) is **55.3%**
— more than half. **Efficacy or futility accounts for 5.7%.**

That ratio is the argument for this whole index. The literature that survives into publication is
heavily weighted toward the 5.7% — trials that failed on biology get written up, because a negative
efficacy result is a finding. The 55% that died of poor recruitment and expired grants leave almost
no trace, so the next team cannot learn from them and re-runs the same design.

**A model that maps the 55% is doing something no published paper does.**

## The intervention list, and why it is not what it looks like

Top stopped agents (non-specific entries excluded): cyclophosphamide (24), cisplatin (18), rituximab
(18), fludarabine (14), carboplatin (13), dexamethasone (13), prednisone (10), gemcitabine (10),
docetaxel (10), paclitaxel (9), pembrolizumab (9), durvalumab (8).

**Every single one's top stop reason is accrual or funding. Not one is futility.**

And the ranking itself is confounded, which the artifact states explicitly:

> These are **usage-weighted stop counts, not failure rates.** Cyclophosphamide appears because it is
> a backbone agent in hundreds of trials, not because it is uniquely disappointing. A true failure
> rate needs the denominator — all trials using that agent — which this query does not retrieve.

I am not going to present a usage-weighted count as a "do not retry" list. That would be the same
error as WS13's novelty claim: a number that looks like a verdict and isn't one.

## Method, and where it is weak

**Normalisation is a first-match heuristic over free text.** The raw string is preserved beside every
category so the classification can be checked rather than trusted. Examples of what real entries look
like:

- `"due to poor recrutment"` → accrual (misspelled)
- `"No satisfactory acrual"` → accrual (misspelled twice)
- `"ethic commitee decision"` → regulatory (misspelled)
- `"Study closed following Phase I portion, insufficient activity to continue to Phase II."` → accrual
- `"Terminated due to suboptimal dosing schedule"` → dosing_or_schedule

I tightened the patterns twice against the real data: unclassified fell from **16.2% → 13.5% →
10.7%** as I added misspellings (`accru`, `recrut`, `ethic`, `cost`) and two new categories
(`programme_discontinued`, `compliance_or_interest`, `dosing_or_schedule`). The remaining 10.7% is
genuinely idiosyncratic.

## Honest limitations

1. **`whyStopped` is free text** written by a human under no schema: misspelled, abbreviated,
   sometimes absent. 11% state nothing at all.
2. **Normalisation is a heuristic** and will misclassify some entries. The raw string is kept for
   exactly this reason.
3. **This records what sponsors SAID, not the true reason.** A sponsor may write "administrative"
   when the real reason is futility. The 5.7% futility figure is a floor, not an estimate.
4. **ClinicalTrials.gov is not the whole record.** Many failures are never registered, and negative
   results often go unpublished even when registered. This index is biased toward trials that were
   at least registered.
5. **Condition matching uses the registry's own field**, which is inconsistent across sponsors.
6. **600 studies is a sample, not the population.** The `--max-studies` cap is a parameter; the
   script pages through the full result set if raised.
7. Not medical advice.

## What this is for

Not a target list. A **prior-art check for trial design**. Before proposing a trial, query this index
for the intervention and condition: if it has been tried and stopped, the stated reason tells you
whether you are repeating a biology failure or an operational one — and those require completely
different fixes.

The next step, if this is worth continuing, is the denominator: pull *all* trials using an agent, not
just the stopped ones, and compute a real failure rate. That is a different query and a bigger pull,
and it is the difference between a usage-weighted count and a measurement.

---

*Every number produced by `ws24_negative_index.py` against the ClinicalTrials.gov v2 API and stored in
`ws24_negative_index.json`. Reproduce with `./run.sh`.*
