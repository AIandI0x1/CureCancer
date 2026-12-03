# WS13: novelty audit — what is actually new in this candidate list

**Date:** 2026-12-03
**Task:** G339:T023 (T11239)
**Code:** `ws13_novelty_audit.py`, `ws13b_novelty_verification.py`

**Not medical advice. No clinical implication.**

---

## Why this exists

WS9–WS12 called DPH6 and C3orf38 "novel-looking" on the strength of two ad-hoc web searches. That
is not a claim a lab can act on, and it is exactly the kind of soft assertion this repo's own
principles say not to make. This replaces the guess with a measured, reproducible literature audit.

## Method

Two passes, because one was not enough.

**Pass 1 — counts.** For 28 genes, four PubMed queries of increasing specificity:

| Query | Question |
|---|---|
| `<gene>` | is the gene studied at all? |
| `<gene> AND cancer` | any cancer literature? |
| `<gene> AND (dependency OR essential OR CRISPR)` | functional dependency work? |
| `<gene> AND (dependency OR essential OR CRISPR) AND cancer` | the exact claim |

**Pass 2 — read the titles.** A count is not a verdict, and pass 1 proved it. C3orf38 returned
exactly **1** hit at the exact claim, which a threshold would call "already studied". Reading the
record shows it is *"A novel tumor mutational burden-based risk model predicts prognosis and
correlates with immune infiltration in ovarian cancer"* (Frontiers in Immunology, 2022) — a TMB
risk model that mentions the gene in passing. Counting alone would have been wrong.

So pass 2 fetches every title and classifies it: a title counts as a dependency study only if it
names a functional or genetic perturbation (dependency, essential, CRISPR, knockout, synthetic
lethal, vulnerability, depletion, ablation, required for).

## The result

| Gene | Hits at exact claim | Dependency studies | Verdict |
|---|---|---|---|
| **DPH6** | 0 | 0 | ~~NOVEL~~ **PRIOR ART AT PATHWAY LEVEL** (WS23) |
| **C3orf38** | 1 | 0 (TMB risk model) | ~~NOVEL~~ **PRIOR ART** (WS23) |
| DPH3 | 1 | 0 (fission yeast stress) | ~~NOVEL~~ **PRIOR ART** (WS23) |
| CENPP | 4 | 0 (all kinetochore biology) | ~~NOVEL~~ **PRIOR ART** (WS23) |
| DARS2 | 3 | 0 (prognostic models) | ~~NOVEL~~ **PRIOR ART** (WS23) |
| ATP1B3 | 5 | 0 (expression/response studies) | ~~NOVEL~~ **PRIOR ART** (WS23) |
| KNTC1 | 8 | 0 by markers, **but see below** | ~~NOVEL~~ **PRIOR ART** (WS23) |
| **ELMO2** | 8 | **1** | **ALREADY STUDIED** |

## Two corrections to my own earlier claims

**1. ELMO2 is published, and I had it at rank 3.** WS9 ranked ELMO2 third of 40 with no idea
anyone had tested it. The literature: *"ELMO2 is a therapeutic vulnerability in mesenchymal-like
and drug-resistant non-small cell lung cancer"* (2026). My screen independently rediscovered a
published vulnerability — which is a **validation of the method**, not a novel finding. I should
have checked this before calling the list a portfolio of opportunities.

**2. KNTC1 is a false negative in my own classifier.** The marker list caught nothing, but reading
the titles shows four knockdown studies: *"KNTC1 knockdown inhibits proliferation and metastases of
liver cancer"* (2023), *"Silencing of KNTC1 inhibits hepatocellular carcinoma cells progression"*
(2023), *"shRNA-mediated knockdown of KNTC1 suppresses cell viability and induces apoptosis"*
(2019), plus a cervical-cancer hub-gene study. KNTC1 is **studied**, and my classifier said
otherwise because those titles use "knockdown"/"silencing" rather than my marker words.

That second error is the more important one: it shows the classifier is a heuristic with a known
failure mode, and the only reason it was caught is that the titles were printed. A count-based or
marker-based verdict alone would have shipped a wrong claim.

## What is actually new, after both passes and manual review

| Gene | Status | Evidence |
|---|---|---|
| **DPH6** | genuinely unstudied as a cancer dependency | 0 hits at the exact claim; its 4 cancer-adjacent papers are lncRNA risk models, a mouse metastasis screen, and a methylation study — none about DPH6 dependency |
| **C3orf38** | genuinely unstudied | 3 papers total in PubMed; the single "exact claim" hit is a TMB risk model |
| DPH3 | unstudied as a dependency | 1 hit, a fission-yeast stress paper |
| CENPP, DARS2, ATP1B3 | no dependency study found | hits are kinetochore biology, prognostic models, expression/response studies |
| ELMO2 | **already published** | 2026 NSCLC vulnerability paper |
| KNTC1 | **studied** | 4 knockdown papers, missed by my markers |

**CORRECTION (2026-12-03, WS23): this section is withdrawn. Zero genes survive.**

The paragraph that stood here claimed "two genes survive as genuinely open: DPH6 and C3orf38."
**Both are wrong**, and the error is in this workstream's query design, not in the literature.

Every query in pass 1 and pass 2 required the **gene symbol**. The papers that matter name the
**pathway**. WS23 re-asked the same question one level up:

```
DPH6 AND (dependency OR essential OR CRISPR) AND cancer   ->  0 hits   (this workstream)
diphthamide AND (dependency OR essential) AND cancer      -> 11 hits   (WS23)
```

**PMID 31437130**, *J Clin Invest* 2019;129(11):5005-5019, establishes CD123 expression plus an
intact diphthamide pathway as the two determinants of tagraxofusp response, DPH1 CpG methylation as
the resistance mechanism, azacitidine rescue, and an ADP-ribosylation assay as a candidate
biomarker, with patient-derived xenografts and a phase 1 trial. That is the DPH6 hypothesis,
published seven years before this repository proposed it.

Re-tested at three breadths (narrow / pathway / therapy), **all seven genes this workstream called
novel fail**: DPH6 0/11/125, DPH3 1/11/125, C3orf38 1/1/0, DARS2 3/1/9, ATP1B3 5/478/1183,
KNTC1 8/769/67, CENPP 4/1246/165.

**The final open count is zero, not two.** See `ws23/WS23-RESULT.md` and `FINDINGS.md` §2.5b.

The limitation that predicted this was already written below, and was not acted on: *"Absence of a
dependency study is not absence of dependency biology."* A caveat that does not change the verdict
is decoration.

## Honest limitations

1. **Title classification is a heuristic.** KNTC1 is proof: four dependency papers, zero marker
   matches. Any gene below should be re-read by a human before being called novel.
2. **Only up to 20 records per gene were read.** A gene with more hits was not exhaustively checked.
3. **Gene symbol ambiguity is unresolved.** A paper using a synonym would be missed entirely.
4. **PubMed counts measure attention, not truth.** A gene with zero hits may be unstudied or
   mis-indexed.
5. **Absence of a dependency study is not absence of dependency biology**, and presence of one is
   not proof of a target.

## What this changes about the chain

The earlier workstreams produced a ranked, tissue-assigned, window-scored, de-duplicated candidate
list. This one tells you which entries are already someone else's project. That is the difference
between handing a lab a list of 37 opportunities and handing them a list of 37 *open* ones — and
the honest answer is that it is closer to 2 open leads plus 35 validations of known biology.

That is a smaller claim than the previous turn made, and it is the true one.

---

*Every count and title produced by the two committed scripts against live PubMed E-utilities; the
query timestamp is recorded in the artifacts. Reproduce with `./run.sh`.*
