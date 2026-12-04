# WS27: the futility gradient was a word choice, not a finding

**Date:** 2026-12-04
**Task:** G339:T040 (T11294)
**Code:** `ws27_futility_fix.py`
**Artifact:** `ws27_futility_fix.json`

**Not medical advice. No clinical implication.**

---

## Why this exists

WS26 measured futility per phase with one query, `AREA[WhyStopped]FUTILITY`, and reported a **7.6×
gradient** (0.5% of Phase 1 stops → 3.8% of Phase 3 stops). Its own limitations section admitted the
defect:

> "AREA[WhyStopped] is a text match, so it catches trials whose stated reason contains 'futility' and
> misses ones that say 'lack of efficacy' or 'no benefit' without the word."

That is not a footnote. **It is the measurement.** A sponsor writing "lack of efficacy" describes the
same event. So WS26's number was a lower bound on a keyword, not a measurement of the concept.

## What the wider net found

Six phrasings, each restricted to stopped trials:

| Phrase | Count |
|---|---|
| lack of efficacy | **193** |
| futility | 175 |
| no benefit | 40 |
| ineffective | 15 |
| "not effective" | 3 |
| poor efficacy | 2 |
| *disease progression* (control) | 19 |

**"Lack of efficacy" is the larger half** — 193 vs 175. WS26 counted only the smaller one.

## The gradient collapses

| Phase | Trials | WS26 (futility only) | Union lower | Union upper |
|---|---|---|---|---|
| EARLY_PHASE1 | 1,974 | 4 | 4 (0.20%) | 5 (0.25%) |
| PHASE1 | 25,375 | 26 | 75 (0.30%) | 130 (0.51%) |
| PHASE2 | 40,300 | 95 | 131 (0.33%) | 261 (0.65%) |
| PHASE3 | 11,132 | 49 | 49 (0.44%) | 71 (0.64%) |
| PHASE4 | 2,628 | 1 | 2 (0.08%) | 3 (0.11%) |

**Phase 3 / Phase 1 ratio:**
- WS26, single keyword: **7.6×**
- WS27, union lower bound: **1.47×**
- WS27, union upper bound: **1.25×**

**The 7.6× was almost entirely an artefact of which word you search for.** Phase 1 trials say "lack of
efficacy" (75 of them) far more often than "futility" (26). Phase 3 trials say "futility" (49) more
than "lack of efficacy" (17). The gradient was **vocabulary drift across phases**, not a change in
the underlying rate.

That is a genuinely useful thing to know — sponsors at different phases describe failure differently —
and it is the opposite of what WS26 concluded.

## What survives

The **direction** survives: futility as a share of trials does rise from Phase 1 (0.30%) to Phase 3
(0.44%), on both bounds. But it is a **1.3–1.5× effect, not 7.6×**, and the absolute numbers are tiny
(49–131 trials per phase out of 11,000–40,000).

**The honest statement:** futility is a rare stated stop reason at every phase, roughly 0.2–0.5% of
trials. It is somewhat more common in Phase 3 than Phase 1, by a factor of about 1.3–1.5, and the
apparent 7.6× in WS26 was a keyword artefact.

## The bug that almost shipped

My first run of this script returned **124,767 for "NOT EFFECTIVE"** — essentially the whole corpus.
Diagnosis: `AREA[WhyStopped]NOT EFFECTIVE` parses `NOT` as a **boolean operator**, so it matched every
trial where the field was absent. The returned trials had `whyStopped: None`.

Quoting the phrase fixed it: `"NOT EFFECTIVE"` → **3**.

I caught this because the number was absurd, not because anything in the pipeline flagged it. So I
added a guard that would have caught it automatically:

```python
bad = {l: n for l, n in phrase_totals.items()
       if n is not None and all_total is not None and n > all_total * 0.5}
if bad:
    print(f"FATAL: phrase counts exceed half the corpus — query is broken: {bad}")
    return 3
```

A count larger than half the corpus is not a finding, it is a broken query. That check now runs before
any union is computed.

I also restricted every phrase count to `TERMINATED,WITHDRAWN,SUSPENDED`, because `whyStopped` is only
populated for stopped trials and an unfiltered phrase can match on other indexed fields.

## Honest limitations

1. **Still a text match.** A sponsor writing "did not meet its primary endpoint" is caught by none of
   these six phrases. The union is a floor on the concept, not a ceiling.
2. **The union is a bounded interval, not a point.** One string can contain two phrasings, so the sum
   double-counts; the largest single phrase cannot. Truth lies between. Width is reported.
3. **Absolute counts are small** (49–131 per phase), so the 1.3–1.5× ratio is itself noisy.
4. **"Disease progression" is a control**, not futility — it means the patient progressed, not that
   the drug failed. It returns 19, far below the futility phrasings, which is reassuring: the
   efficacy-adjacent vocabulary is not dominated by a different event.
5. Registered trials only; the field is free text and inconsistently completed.
6. Not medical advice.

## What this changes

WS26's correction of WS24 stands in structure but not in magnitude. WS24 said futility was 5.7% of
stops; WS26 said that was a phase-composition artefact with a 7.6× gradient; WS27 says the gradient is
real but **1.3–1.5×**, and most of WS26's apparent effect was vocabulary.

Three workstreams, three successive shrinks of the same number: 5.7% → 7.6× gradient → 1.4× gradient.
Every step came from asking what the measurement actually measured.

---

*Every number produced by `ws27_futility_fix.py` against the ClinicalTrials.gov v2 API and stored in
`ws27_futility_fix.json`. Reproduce with `./run.sh`.*
