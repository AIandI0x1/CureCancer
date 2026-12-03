# WS17: measured drug response does not support the WS16 direction claim

**Date:** 2026-12-03
**Task:** G339:T027 (T11245)
**Inputs:** PRISM Repurposing 20Q2 dose-response + DepMap 26Q3 Chronos
**Code:** `ws17_drug_proxy.py`

**Not medical advice. No clinical implication.**

---

## What this closes

WS16 found DPH6 dependency 2.37× enriched in haematopoietic lines and connected it to diphthamide,
the target of the diphtheria-toxin payload in tagraxofusp. But WS16 stated plainly that its
direction claim — *dependency implies intact pathway implies toxin sensitivity* — was **reasoning
from mechanism, not a measured relationship**. This is the attempt to measure it.

## What could and could not be tested

**Tagraxofusp cannot be tested here.** It is a biologic (IL-3 fused to diphtheria toxin) and PRISM
Repurposing covers **small molecules only**. That is a hard limit, not a choice.

**A proxy can be tested.** PRISM includes **NH125**, annotated in its metadata as a *"eukaryotic
translation elongation factor 2 inhibitor."* eEF2 is the exact protein whose diphthamide
modification the diphtheria toxin ADP-ribosylates. If DPH6 dependency marks an intact, actively
remodelled eEF2 pathway, those lines should respond differently to an eEF2-directed compound.

## The result: null, and in the wrong direction

AUC from the dose-response curves; **lower AUC = more sensitive**.

| Compound | n dep | n ind | AUC dep | AUC ind | difference | p |
|---|---|---|---|---|---|---|
| homoharringtonine | 120 | 725 | 0.580 | 0.613 | −0.033 | **1.3e-03** |
| bruceantin | 45 | 349 | 0.535 | 0.558 | −0.023 | 3.8e-02 |
| harringtonine | 45 | 337 | 0.743 | 0.759 | −0.016 | 8.3e-02 |
| **NH125 (eEF2)** | 44 | 353 | 0.866 | 0.843 | **+0.023** | **0.16** |
| puromycin | 42 | 344 | 0.731 | 0.742 | −0.010 | 0.21 |
| cycloheximide | 42 | 344 | 0.773 | 0.782 | −0.009 | 0.35 |
| emetine | 45 | 343 | 0.576 | 0.580 | −0.004 | 0.36 |

**The eEF2 compound is the one that goes the wrong way.** DPH6-dependent lines have *higher* NH125
AUC — they are **less** sensitive, not more — and the difference is not significant (p=0.16).

The only significant hit is homoharringtonine (p=0.0013), which is a general translation inhibitor
and has nothing to do with eEF2 specifically.

## A broken control I caught and replaced

My first version used **RPL5** as a pan-essential control. It returned nothing, and the reason is
that it *cannot* work: RPL5 is dependent in **100% of lines** (frac_dep = 1.0, mean −2.146), so
there is no independent group to compare against. A control with an empty arm is not a passing
control, it is a silent one.

Replaced with **RFK** and **ATIC** — genes that genuinely split lines and have no eEF2 connection:

| Gene | NH125 difference | p |
|---|---|---|
| RFK | −0.011 | 0.15 |
| ATIC | −0.007 | 0.24 |

Both null, and null across the whole panel. So the panel is quiet for unrelated genes, which means
the DPH6/NH125 null is a real null rather than a dead assay.

## Verdict

**The WS16 direction claim is not supported by measured drug response.** DPH6 dependency does not
predict sensitivity to an eEF2-directed compound, and if anything points weakly the other way.

What this does and does not mean:

- **Does not** disprove that diphthamide matters for diphtheria-toxin payloads. That mechanism is
  established in the literature (J Clin Invest 2019, PMID 31437130) and is not in question.
- **Does not** disprove that DPH6 is a selective dependency. WS16's 2.37× enrichment (p=5.6e-09)
  stands on its own measurement.
- **Does** remove the inferential bridge I built between them. "DPH6-dependent lines will be
  tagraxofusp-sensitive" is now an unsupported claim, and it should not appear in the repo as if
  it were supported.

The correct statement after WS17 is narrower: **DPH6 is a haematopoietic-enriched selective
dependency whose pathway is the target of an approved drug's payload. Whether that makes those
tumours more drug-sensitive is untested, and this proxy test did not detect it.**

## Honest limitations

1. **NH125 is a proxy, not the drug.** Its eEF2 annotation comes from PRISM metadata; its
   selectivity is not established by this analysis.
2. **AUC across cell lines is confounded** by lineage, proliferation rate and general drug
   sensitivity.
3. **PRISM 20Q2 and DepMap 26Q3 are different vintages.**
4. **A null does not disprove the mechanism.** It means this proxy does not detect it.
5. **n=44 dependent lines for NH125** — modest power; a real effect of this size would be missed.
6. Cell lines are not tumours.

## Where the chain stands

| Stage | Result |
|---|---|
| WS9 | selective dependency ranking, 29/31 published recovery |
| WS10 | lineage assignment, HNF1B→kidney, RFK→haematopoietic |
| WS11 | therapeutic window, NMNAT1→AML |
| WS12 | de-duplication, purine clusters 0.52–0.56 |
| WS13 | novelty audit, 2 open leads |
| WS14 | DPH6→DPH1/2/5 complex |
| WS15 | C3orf38 integrin hypothesis **refuted** |
| WS16 | DPH6 2.37× haematopoietic enrichment |
| WS17 | WS16 direction claim **not supported by measured drug response** |

Two leads entered WS14. Both have now had their mechanistic extensions tested on independent data,
and both extensions failed. What survives is the measurement, not the story: DPH6 is a real
haematopoietic-enriched selective dependency; C3orf38 is a real CNS-enriched one. Neither has a
validated mechanism.

That is a smaller and more honest position than the chain held three turns ago.

---

*Every number produced by `ws17_drug_proxy.py` from PRISM Repurposing 20Q2 and the pinned DepMap
file. Reproduce with `./run.sh`.*
