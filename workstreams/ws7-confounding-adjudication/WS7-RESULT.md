# WS7: is the contact-sport cancer signal biology or confounding?

**Date:** 2026-12-03
**Task:** G339:T012 (T11212)
**Code:** `ws7_confounding_adjudication.py`
**Artifact:** `ws7_confounding_adjudication.json`

**Not medical advice. No clinical implication.**

---

## The question, stated so it can be answered

`research/notes/cte-and-cancer.md` §2 lists seven cohort studies and then offers a reading: the
short-term TBI excess is "plausibly explained by tumours found on post-injury imaging," and the
long-term Danish data "point the other way."

That is a reading, not an adjudication. It never asks the question that decides whether any of this
is biology:

> **Which direction would each confounder push the estimate, and is the observed effect big enough
> to survive it?**

A confounder that pushes the *same* direction as the finding is a candidate explanation. One that
pushes *against* it cannot explain the finding at all.

## The seven studies

| Study | PMID | Cancer estimate | All-cause SMR | Verdict |
|---|---|---|---|---|
| Lehman 2012 | 22955124 | none reported | 0.53 (0.48–0.59) | cannot adjudicate |
| **Mackay 2019** | 31633894 | lung cancer HR **0.53** (0.40–0.70) | lower to 70y | **confounded — smoking** |
| Nguyen 2019 | 31125098 | none reported | — | cannot adjudicate |
| **Phelps 2022** | 35442450 | lung SMR **0.26** (0.05–0.77); brain/NSC SMR **3.82** (1.04–9.77) | 0.54 (0.42–0.67) | **mixed** |
| Luster 2026 | 42534468 | none reported | 0.70 (0.67–0.74) | cannot adjudicate; supplies the method |
| **Chen 2012** | 22320191 | brain tumour HR **4.67** (1.84–11.83), 3y | — | **confounded — surveillance** |
| **Munch 2015** | 25416827 | astrocytoma RR **1.14** (0.87–1.46) 1–4y; **0.68** (0.49–0.90) 5+y; TBI **0.32** (0.10–0.75) | — | **survives** |

**Four of seven report no cancer estimate in their abstract.** The adjudicable set is three, not seven.

## The arithmetic that decides it

Every contact-sport cohort here has all-cause mortality well below 1 — **0.53, 0.54, 0.70**. That is
the healthy-worker signature, and it mechanically depresses every cause-specific SMR. **A cancer SMR
below 1 is the default, not a finding.**

Phelps 2022 makes this concrete: lung cancer SMR 0.26 against all-cause SMR 0.54 gives a ratio of
**0.48**. Lung cancer is under-represented beyond the cohort's overall advantage — but on very few
deaths (CI 0.05–0.77) and with smoking unmeasured.

**Luster 2026 supplies the method the others lack.** It measured competing-risk inflation directly
for neurodegenerative death: a factor of **1.30**, leaving a residual SMR of 3.04 (2.63–3.50). No
cancer study here does the equivalent.

## Verdict by study

**Mackay 2019 — confounded by smoking.** The best-designed study in the set: controls matched on
sex, age **and social deprivation**, so SES is partly handled. Lung cancer HR 0.53 survives that.
But smoking is the dominant cause of lung cancer and was not measured, and this generation of
professional athletes had substantially lower smoking prevalence. The same paper found ischaemic
heart disease HR 0.80 (0.66–0.97) — the same smoking signal in a different organ.

**Chen 2012 — confounded by surveillance and reverse causation.** Nine brain cancers in each cohort
over three years. Both plausible explanations push the estimate **up**, the same direction as the
observed HR of 4.67. A head injury prompts imaging; imaging finds tumours already there. Three years
is too short for a tumour to arise from the injury and be diagnosed.

**Phelps 2022 — the study that shows why direction matters.** The lung deficit is confounded. The
brain/NSC excess of 3.82 runs **against** healthy-worker selection, against fitness, against lower
smoking. No confounder in the list can produce an effect pointing the other way. But the CI is
1.04–9.77: the lower bound clears 1.0 by 0.04, on a handful of deaths.

**Munch 2015 — the one that survives.** 8.2 million Danes, 404,812 with structural brain injury, and
a follow-up long enough to escape surveillance bias. The 1–4 year RR of 1.14 is null, exactly as
detection bias would predict if that were the mechanism. The 5+ year RR of **0.68 (0.49–0.90)** and
the TBI 5+ year RR of **0.32 (0.10–0.75)** run the **opposite** way to every confounder named here:
surveillance and competing risk both push up.

## The answer

**Neither, as stated.**

- The cancer **deficits** are confounded: healthy-worker effect plus lower smoking prevalence. The
  one study that matched on deprivation still could not measure smoking.
- The cancer **excesses** split: the short-term brain-tumour excess after TBI is surveillance and
  reverse causation.
- The **long-term Danish astrocytoma deficit** (RR 0.68 at 5+ years, TBI RR 0.32) runs against every
  named bias and is not explained by any of them.

**That single estimate is the only thing here that would survive adjudication, and it points toward
LOWER risk, not higher.** Which is the opposite of what the CTE-and-cancer thread was hoping for.

## What would settle it

1. A cohort with **measured** smoking, BMI and physical activity — none of these seven has it.
2. Cause-specific cancer SMRs reported **with the competing-risk inflation factor applied**, the way
   Luster 2026 did for neurodegenerative death.
3. A **within-athlete comparison** (Nguyen 2019's design) carried out for cancer rather than
   neurodegeneration — removes healthy-worker selection by construction.
4. Follow-up **longer than 3 years** for the TBI question, since the Danish data show the sign flips
   after 5.

## What this note refuses to claim

This does **not** convert the inverse-comorbidity literature into evidence that contact sports
protect against cancer. Inverse comorbidity between neurodegeneration and cancer is a population-level
association with several competing explanations — competing risk, detection, shared genetic
architecture. It is not a mechanism, and it does not license a claim about athletes.

## Honest limitations

1. Every number is transcribed from a published abstract, not re-derived from cohort data.
2. The ratio-to-all-cause arithmetic is a crude adjustment; it assumes the cause-specific and
   all-cause deficits arise from the same selection process.
3. Four of seven studies report no cancer estimate in their abstract, so the adjudicable set is three.
4. Abstract-level reading cannot detect a mis-specified model in the original paper.
5. Not medical advice.

---

*All seven PMIDs verified against PubMed on 2026-12-03. Reproduce with `./run.sh`.*
