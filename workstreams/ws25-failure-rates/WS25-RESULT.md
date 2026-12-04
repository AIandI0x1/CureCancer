# WS25: real failure rates — the denominator WS24 was missing

**Date:** 2026-12-04
**Task:** G339:T038 (T11292)
**Code:** `ws25_failure_rates.py`
**Artifact:** `ws25_failure_rates.json`

**Not medical advice. No clinical implication.**

---

## Why this exists

WS24 built a negative-results index and then refused to call its intervention ranking a failure
rate, because it had no denominator:

> "These are USAGE-WEIGHTED stop counts, not failure rates. Cyclophosphamide appears because it is a
> backbone agent in hundreds of trials, not because it is uniquely disappointing. A real failure rate
> needs the denominator — all trials using that agent — which this query does not retrieve."

This retrieves the denominator. ClinicalTrials.gov's `countTotal=true` returns exact counts, so for
each agent: **(TERMINATED + WITHDRAWN) / all registered cancer trials using it.**

## The rates

25 agents, 25 × 4 queries against the v2 API.

| Agent | Trials | Stopped | Stop rate |
|---|---|---|---|
| temsirolimus | 627 | 128 | **20.4%** |
| sunitinib | 572 | 113 | 19.8% |
| atezolizumab | 959 | 185 | 19.3% |
| fludarabine | 2,178 | 414 | 19.0% |
| bortezomib | 1,004 | 184 | 18.3% |
| azacitidine | 1,056 | 191 | 18.1% |
| sorafenib | 832 | 149 | 17.9% |
| nivolumab | 1,917 | 342 | 17.8% |
| rituximab | 1,909 | 337 | 17.7% |
| pembrolizumab | 2,891 | 513 | 17.7% |
| ipilimumab | 937 | 164 | 17.5% |
| everolimus | 668 | 114 | 17.1% |
| lenalidomide | 1,154 | 182 | 15.8% |
| dexamethasone | 2,314 | 356 | 15.4% |
| docetaxel | 3,085 | 469 | 15.2% |
| gemcitabine | 3,557 | 542 | 15.2% |
| durvalumab | 883 | 130 | 14.7% |
| cyclophosphamide | 4,834 | 708 | 14.6% |
| bevacizumab | 2,908 | 407 | 14.0% |
| prednisone | 1,339 | 184 | 13.7% |
| doxorubicin | 2,867 | 387 | 13.5% |
| carboplatin | 4,255 | 568 | 13.3% |
| cisplatin | 5,051 | 648 | 12.8% |
| paclitaxel | 5,505 | 707 | 12.8% |
| trastuzumab | 1,722 | 211 | **12.3%** |

**Mean 16.2%, range 12.3%–20.4%.** A remarkably tight band: every agent here lands between roughly
one in eight and one in five.

## The finding: WS24's caution was warranted, and then some

WS24 ranked agents by stop *count* and refused to call it a failure rate. I tested whether that
refusal was justified by correlating WS24's counts against WS25's rates across the 15 agents present
in both:

```
Spearman(WS24 stop count, WS25 stop rate) = +0.024
```

**Essentially zero.** WS24's ranking carried no information about actual reliability. Cyclophosphamide
topped it at 24 stops — and sits at 14.6%, below the mean. Fludarabine was 7th by count and is 4th
by rate. The count ranking was noise with respect to the question anyone actually cares about.

That is the concrete demonstration of why a denominator matters, and it validates the decision not to
ship the count as a verdict.

## The second finding: widely-tested agents stop *less* often

```
Spearman(total trials, stop rate) = −0.644
```

A moderate negative correlation. The more an agent is used, the lower its stop rate. The three
most-tested agents — paclitaxel (5,505), cisplatin (5,051), cyclophosphamide (4,834) — have rates of
12.8%, 12.8% and 14.6%, all below the 16.2% mean. The least-tested — sunitinib (572) and temsirolimus
(627) — sit at 19.8% and 20.4%, the top of the range.

Plausible reading: well-established agents have known-safe protocols, better-powered designs, and
investigators who know what accrual looks like. Novel agents carry more operational risk. **But this
is a correlation across 25 agents and I am not going to over-read it** — an alternative explanation is
that older agents have had longer to accumulate completed trials in the denominator.

## What this is not

**A stop rate is not a failure rate in the sense a patient cares about.** A trial can stop for accrual
with the drug perfectly fine. WS24 measured *why* trials stop: 32.5% accrual, 17.2% funding, 5.7%
futility. So read each rate **beside** the dominant reason, never instead of it.

High rate + accrual reason = the field could not recruit.
High rate + futility reason = something different.

## Honest limitations

1. **Registered trials only.** Agents tested mostly outside the registry are undercounted.
2. **The intervention field is free text**, so name variants split one agent across rows (brand vs
   generic). This will *understate* totals and therefore *overstate* rates for agents with many
   aliases.
3. **`query.intr` matches broadly** — a trial listing an agent as a comparator may be included.
4. **TERMINATED ≠ WITHDRAWN.** Withdrawn often means the trial never started; I sum them because both
   represent a trial that did not deliver, but they are different events.
5. **25 agents is a sample**, chosen to span cytotoxics, targeted agents and checkpoint inhibitors.
   It is not the space.
6. **A stop rate is not an efficacy signal** and must not be read as one.
7. Not medical advice.

## What this enables

A defensible prior. If you are designing a cancer trial with an established agent, the base rate of
not finishing is roughly **1 in 6**, and the dominant reason will be accrual, not biology. That is a
number you can plan against — power calculations, site count, recruitment timeline — and it comes from
the registry rather than from folklore.

The next step, if this continues, is to split the rate by phase. A Phase I and a Phase III have very
different stop dynamics, and averaging them is the same mistake as averaging the stop reasons.

---

*Every number produced by `ws25_failure_rates.py` against the ClinicalTrials.gov v2 API and stored in
`ws25_failure_rates.json`. Reproduce with `./run.sh`.*
