# WS28: read the strings, don't count keywords

**Date:** 2026-12-04
**Task:** G339:T041 (T11295)
**Code:** `ws28_whystopped_read.py`
**Artifact:** `ws28_whystopped_read.json`

**Not medical advice. No clinical implication.**

---

## Why this exists

WS27 measured futility with six keyword queries and could only report a **bounded interval**, because
one `whyStopped` string can contain two phrasings and the count API cannot resolve the overlap. Its
own limitation:

> "The union is a bounded interval, not a point estimate; the width is reported."

That was a workaround for not having the text. **The text is available.** This fetches every stopped
cancer trial's `whyStopped` string and classifies it directly, so futility becomes a point estimate
with an auditable sample rather than an interval with a shrug.

## What it found

**4,000 stopped cancer trials**, read individually and classified with an ordered rule set.

| Category | n | % |
|---|---|---|
| **accrual** | 1,341 | **33.5%** |
| **funding_or_sponsor** | 826 | **20.6%** |
| unclassified | 484 | 12.1% |
| not_stated | 424 | 10.6% |
| **efficacy_or_futility** | 228 | **5.7%** |
| safety_or_toxicity | 208 | 5.2% |
| pi_or_site | 163 | 4.1% |
| design_or_protocol | 154 | 3.9% |
| administrative_or_other | 83 | 2.1% |
| regulatory_or_irb | 67 | 1.7% |
| covid_or_external | 22 | 0.6% |

## The gradient, as a point estimate

| Phase | Futility / stopped | Futility % |
|---|---|---|
| EARLY_PHASE1 | 2 / 69 | 2.90% |
| **PHASE1** | 59 / 1,204 | **4.90%** |
| PHASE2 | 109 / 1,325 | 8.23% |
| **PHASE3** | 32 / 307 | **10.42%** |
| PHASE4 | 2 / 83 | 2.41% |

**Phase 3 / Phase 1 = 2.1×.** A clean monotone rise from Phase 1 through Phase 3, then a drop at
Phase 4 (which is post-approval and rarely stops for futility — only 83 stopped trials there).

## Three workstreams, three different answers — and why

| Workstream | Method | Phase3/Phase1 |
|---|---|---|
| WS26 | one keyword (`FUTILITY`) | 7.6× |
| WS27 | six keywords, union bounds | 1.25–1.47× |
| **WS28** | **read the actual strings** | **2.1×** |

Each successive method was less wrong than the last, and the answer moved each time:

- **WS26 over-counted the gradient** because Phase 3 sponsors happen to write the word "futility"
  while Phase 1 sponsors write "lack of efficacy". Keyword frequency is not event frequency.
- **WS27 under-counted it** because its six phrases still missed phrasings like bare "Efficacy",
  "Lack of sufficient clinical benefit", and "no value in finding efficacy" — and because it could
  only bound the union rather than resolve it.
- **WS28 reads what the sponsor actually wrote**, so the classification follows the meaning rather
  than the vocabulary.

**2.1× is the number I would defend.** It comes from reading 4,000 strings, it is a point estimate,
and the classifier's residue is reported.

## The classifier is auditable, and that is the point

Every category carries a sample of the raw strings that landed in it, so a reader can check the
classification instead of trusting it. The residue — 484 strings the rules did not cover — is
reported at 12.1% and sampled, not hidden.

Real strings from the residue, which is why the rules keep getting tightened:

```
'Logistical issues'
'No satisfactory acrual'                    (misspelled)
'Efficacy'                                  (bare word)
'Lack of sufficient clinical benefit'
'no value in finding efficacy'
'Study drug no longer available.'
'Drug provider decided not to move forward with the study.'
'Due to the promulgation of State Council Order No. 818, ... prohibited'
```

I tightened the rule set twice against these: unclassified fell **14.15% → 12.1%**, and the futility
count rose from 166 to 228 as bare "efficacy" and "clinical benefit" phrasings were captured.

## The ordering choice, stated

A string like *"terminated due to slow accrual and lack of efficacy"* matches two concepts.
**First-match-wins is a choice, and it is wrong for some strings.** The order is:

```
efficacy → safety → accrual → funding → regulatory → pi_or_site
→ covid_or_external → design → administrative
```

Efficacy comes first because when a trial stops for both a scientific and an operational reason, the
scientific one is the more informative fact about the drug. A reader who disagrees can see the order
in the artifact and re-derive.

## Honest limitations

1. **The classifier is a rule set, not a reader.** It will misclassify strings whose meaning depends
   on context. 12.1% it does not classify at all.
2. **First-match-wins collapses strings stating two reasons**; the second reason is lost.
3. **The residue is the real coverage measure** and is reported at 12.1%, sampled.
4. **4,000 is a cap**, not the whole population. The `--max-studies` parameter pages further.
5. **Registered trials only**; `whyStopped` is free text and inconsistently completed — 10.6% state
   nothing at all.
6. **A futility stop is a trial that stopped for that stated reason**, not proof the drug does not
   work.
7. Not medical advice.

## What this settles

The operational finding is stable across all four workstreams and all three methods: **accrual plus
funding is 54% of stopped cancer trials, and futility is under 6%.** That has not moved.

What moved is the phase gradient, three times, and the lesson is the same one this repository keeps
teaching: **a keyword count is not a measurement of a concept.** WS26 counted a word. WS27 counted
six words. WS28 read the sentences.

---

*Every number produced by `ws28_whystopped_read.py` against the ClinicalTrials.gov v2 API and stored
in `ws28_whystopped_read.json`. Reproduce with `./run.sh`.*
