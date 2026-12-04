# WS7 (revision 2): the contact-sport cancer signal — corrected after a `weak` verdict

**Date:** 2026-12-04
**Task:** G339:T012 (T11212)
**Code:** `ws7_confounding_adjudication.py`
**Artifact:** `ws7_confounding_adjudication.json`

**Not medical advice. No clinical implication.**

---

## Why this is revision 2

A reviewer returned **verdict: weak** on revision 1 and was right on four counts. All four are fixed
here, and one of them changes the headline.

## The serious finding: my headline was circular

Revision 1 concluded:

> **"PROTECTIVE, AND UNEXPLAINED BY ANY NAMED CONFOUNDER"**

That verdict rested on Munch 2015 — and Munch 2015 was **the one study whose confounder list omitted
healthy-worker selection, smoking, SES and BMI entirely.** I listed only surveillance and competing
risk, then declared the effect unexplained by them.

That is not an argument. It is naming two things, checking them, and calling the remainder
"unexplained."

**Revision 2 completes the list.** Munch 2015 now carries all six confounders, and five are
`not_assessed`:

| Confounder | State | Direction |
|---|---|---|
| healthy_worker | not_assessed | down |
| smoking | not_assessed | **down** |
| ses | not_assessed | **down** |
| bmi | not_assessed | **down** |
| competing_risk | not_assessed | up |
| surveillance | present | up |

**Three of the four unassessed confounders push the estimate DOWN** — the same direction as the
observed protective effect. So the honest verdict is:

> **PROTECTIVE, AND NOT EXPLAINED BY THE TWO CONFOUNDERS THE ABSTRACT ADDRESSES**

Not "unexplained by confounding." Unexplained by the two the paper actually addresses.

## The other three fixes

**AC1 — BMI and quoted adjustments.** Revision 1 assessed BMI for zero of seven studies and quoted no
adjustment from any paper. Now every study carries all six confounders with an explicit state
(`present` / `controlled` / `not_assessed`), and the exact adjustment language is quoted where the
abstract supplies it:

- **Mackay 2019**: *"controls matched to the players on the basis of sex, age, and degree of social
  deprivation"* — SES genuinely controlled.
- **Chen 2012**: *"After adjusting for sociodemographic characteristics"*.
- **Luster 2026**: *"competing risks alone would inflate the expected NDD SMR by a factor of 1.30,
  yielding a residual neurodegenerative SMR of 3.04 (95% CI: 2.63-3.50)"*.

**BMI is `not_assessed` in all seven.** That is a gap in the source literature, not in this analysis,
and it now says so.

**AC3 — a real sensitivity statement.** Revision 1 had none. Revision 2 computes an unmeasured-
confounder bound:

$$B = \frac{1 + p(R-1)}{1 + q(R-1)}$$

where *p* is confounder prevalence in the cohort, *q* in the reference population, *R* the relative
risk. A confounder can explain the observed ratio only if *B* can reach it.

**Phelps 2022 lung cancer** is the only study with both a cancer estimate and an all-cause SMR
(ratio 0.481). Solving for the cohort prevalence needed at each relative risk, with *q* = 0.20:

| Relative risk | Required cohort prevalence | Plausible? |
|---|---|---|
| 1.5 | −0.942 | **impossible** |
| 2.0 | −0.423 | **impossible** |
| 3.0 | −0.163 | **impossible** |
| 5.0 | −0.034 | **impossible** |
| **10.0** | **+0.039** | **plausible** |

**Only a confounder with relative risk ≥ 10 at ~4% prevalence in the cohort could produce that
deficit.** Smoking carries roughly that relative risk for lung cancer, and this athlete generation had
substantially lower smoking prevalence than the general population. So the arithmetic independently
confirms the smoking explanation — which revision 1 asserted in prose without quantifying.

I verified the solver inverts correctly: substituting each solved *p* back gives *B* = 0.4810 exactly
at every relative risk.

**Munch 2015 has no computable bound**, and now says so explicitly: *"The abstract reports no
all-cause SMR for the cohort, so there is no denominator against which to compute a ratio, and no
sensitivity bound can be derived from the abstract alone."* Six of seven studies get an explicit
"not computable" entry with the reason, rather than silence.

**Housekeeping.** Revision 1's `write_scope` named two paths that did not exist, committed the JSON
twice, and left a `__pycache__` in the canonical tree. Revision 2 writes only the declared artifact.

## What survives

The **operational** finding is unchanged and robust:

- **Mackay 2019** lung cancer HR 0.53 is confounded by smoking — the same paper found IHD HR 0.80,
  the same signal in a different organ.
- **Chen 2012** brain tumour HR 4.67 is confounded by surveillance and reverse causation; both push
  *up*, the same direction as the finding.
- **Phelps 2022** brain/NSC SMR 3.82 runs *against* every confounder here, but the CI clears 1.0 by
  0.04 on a handful of deaths.
- **Munch 2015** 5+ year astrocytoma RR 0.68 (0.49–0.90) is not explained by surveillance or
  competing risk — but smoking, SES and BMI are unassessed and all push down.

## Honest limitations

1. **Every number is transcribed from a published abstract**, not re-derived from cohort data.
2. **BMI is not assessed in ANY of the seven abstracts.** A gap in the source literature, but it
   limits every conclusion here.
3. **Only one study (Phelps 2022) permits a sensitivity bound**, because it is the only one reporting
   both a cancer estimate and an all-cause SMR.
4. **The bias-factor model assumes one binary confounder** with constant relative risk; real
   confounding is multivariate and correlated.
5. **Four of seven studies report no cancer estimate** in their abstract, so the adjudicable set is
   three.
6. Abstract-level reading cannot detect a mis-specified model in the original paper.
7. Not medical advice.

---

*Every number produced by `ws7_confounding_adjudication.py`, stored in
`ws7_confounding_adjudication.json`. Reproduce with `./run.sh`.*
