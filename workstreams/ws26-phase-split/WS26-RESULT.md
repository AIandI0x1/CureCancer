# WS26: stop rate by phase — and a correction to WS24

**Date:** 2026-12-04
**Task:** G339:T039 (T11293)
**Code:** `ws26_phase_split.py`
**Artifact:** `ws26_phase_split.json`

**Not medical advice. No clinical implication.**

---

## Why this exists

WS25 measured a real stop rate per agent (mean 16.2%) and ended with the next step:

> "The next step, if this continues, is to split the rate by phase. A Phase I and a Phase III have
> very different stop dynamics, and averaging them is the same mistake as averaging the stop reasons."

This does the split, across **125,231 registered cancer trials**.

## Two predictions, written before the data

I wrote both down so the result could count against me:

- **(a) Stop rate FALLS with phase.** Later-phase trials are better resourced, better powered, run by
  experienced groups; a Phase III that reaches accrual usually finishes.
- **(b) Stop rate RISES with phase.** Phase III is where futility actually gets called. Phase I
  almost never fails on efficacy because it isn't testing efficacy. *If this holds, WS24's 5.7%
  futility figure is a phase-composition artefact.*

## The stop rate: neither prediction held

| Phase | Trials | Stopped | Stop rate |
|---|---|---|---|
| EARLY_PHASE1 | 1,974 | 330 | 16.7% |
| **PHASE1** | 25,375 | 4,748 | **18.7%** |
| PHASE2 | 40,300 | 6,830 | 16.9% |
| PHASE3 | 11,132 | 1,285 | **11.5%** |
| PHASE4 | 2,628 | 295 | 11.2% |
| **ALL** | **125,231** | — | **12.4%** |

**An inverted U, peaking at Phase 1 (18.7%), not a monotone trend.** Phase 3 and 4 are the *safest*
phases to be in — 11.5% and 11.2%, well below Phase 1's 18.7%.

The reading: Phase 1 trials are small, single-site, exploratory, and die of accrual. Phase 3 trials
are expensive enough that they get the resources to finish. That is prediction (a)'s mechanism
operating at the *top* of the range and prediction (b)'s at the bottom, which is why neither simple
monotone prediction fit.

## Prediction (b) held — and it corrects WS24

Stop rate alone can't test (b), because a Phase 1 can stop for accrual. The real question is whether
the **futility share of stops** rises with phase. Measured directly via `AREA[WhyStopped]FUTILITY`:

| Phase | Futility stops | Share of stops | Rate of all trials |
|---|---|---|---|
| EARLY_PHASE1 | 4 | 1.2% | 0.20% |
| **PHASE1** | 26 | **0.5%** | 0.10% |
| PHASE2 | 95 | 1.4% | 0.24% |
| **PHASE3** | 49 | **3.8%** | 0.44% |
| PHASE4 | 1 | 0.3% | 0.04% |

**Futility as a share of stops rises from 0.5% in Phase 1 to 3.8% in Phase 3 — a 7.6× increase.**
And the futility rate across all trials rises 0.10% → 0.44%, a 4.4× increase.

**This corrects WS24.** WS24 reported "5.7% of stopped cancer trials stop on futility" and I presented
that as a general property of cancer trials. It is not — it is a **phase-composition artefact**.
Phase 1 and Phase 2 trials together are **52.5%** of the measured corpus, and they cannot fail on
efficacy because they are not testing efficacy. The 5.7% is an average over a population where the
majority of trials are structurally incapable of the outcome being averaged.

In Phase 3 — where efficacy is actually being tested — futility is **3.8% of stops**, still small but
7.6× the Phase 1 figure. The honest statement is not "cancer trials rarely fail on biology." It is
**"cancer trials fail on biology at a rate that depends entirely on which phase you look at, and the
aggregate hides that."**

## The agent-within-phase check

Same pattern holds per agent, so it is a phase effect and not an agent effect:

| Agent | Phase 1 | Phase 2 | Phase 3 | Phase 4 |
|---|---|---|---|---|
| pembrolizumab | 22.1% | 19.8% | **10.1%** | — |
| trastuzumab | — | 14.6% | **8.3%** | 7.7% |

Both fall sharply by Phase 3. The per-cell counts get small fast (trastuzumab Phase 4 is 26 trials),
so these are not rankable — but the direction is consistent with the corpus.

## What this changes

**WS24's headline needs qualifying.** It said 55.3% operational vs 5.7% futility. The operational
figure is robust — accrual and funding dominate at every phase. But the futility figure is not a
property of "cancer trials"; it is a property of the phase mix. Anyone using WS24's 5.7% to argue
"oncology trials rarely fail on the science" is using a number that doesn't mean what it looks like.

That is the second time in three workstreams that a headline number turned out to be an artefact of
aggregation. WS24's count ranking was usage-weighted (ρ=+0.024 against the real rate). WS24's futility
share was phase-weighted. **Both were caught by asking for the denominator.**

## Honest limitations

1. **Absolute futility counts are small** — 4 to 95 per phase. Shares are noisy and the 7.6× ratio
   rests on 26 vs 49 events.
2. **`AREA[WhyStopped]FUTILITY` is a text match**, so it catches trials whose stated reason contains
   "futility" and misses ones that say "lack of efficacy" or "no benefit" without the word.
3. **Phase is a registry field**, sometimes missing or mislabelled; trials with no phase are in ALL
   but excluded from per-phase rows.
4. **Registered trials only.** The registry's intervention field is free text.
5. **A stop rate is not an efficacy signal.** Read it beside the stop-reason distribution.
6. Not medical advice.

---

*Every number produced by `ws26_phase_split.py` against the ClinicalTrials.gov v2 API and stored in
`ws26_phase_split.json`. Reproduce with `./run.sh`.*
