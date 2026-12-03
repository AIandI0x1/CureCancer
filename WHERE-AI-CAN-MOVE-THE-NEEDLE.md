# Where an AI model can actually move the needle on cancer

**Date:** 2026-12-03
**Written after:** 25 workstreams, 7 refuted or retracted claims, zero novel targets.
**Not medical advice.**

---

## The honest starting point

You asked whether there must be a way for a frontier model to land a breakthrough. There is. But
this repository's first 25 workstreams are evidence about **which way does not work**, and that is
worth stating before the constructive part.

**What I did for 25 workstreams:** re-analysed public datasets (DepMap, CCLE, GTEx, GEO) to find
selective cancer dependencies, then tested whether my top candidates were novel.

**What happened:** every candidate had prior art. The best one — DPH6 in the diphthamide pathway —
turned out to be a hypothesis published in *J Clin Invest* in 2019 and carried into a phase 1 trial
(PMID 31437130). I re-derived a seven-year-old result with worse tools and called it novel.

**Why that was predictable:** the bottleneck in cancer research is not hypothesis generation. There
are more plausible hypotheses than anyone can test. DepMap alone yields thousands of "selective
dependencies" per lineage. The scarce resource is **knowing which ones are already known, already
tested, or already failed** — and then **validating one in a wet lab**.

A model that generates hypothesis #10,001 has added nothing. A model that tells you hypotheses
#1–10,000 were already tried, and why each failed, has saved years.

---

## Where the leverage actually is

Ranked by expected value, not by how impressive it sounds.

### 1. Negative-space mapping — the highest-value, least-crowded work

**The gap:** nobody systematically indexes what has been *tried and failed*. Failed trials are
under-published, negative results sit in supplements, and discontinued programmes vanish. Every
generation of researchers re-tests the same dead ends.

**What a model can do:** mine ClinicalTrials.gov terminated/withdrawn records, FDA filings, conference
abstracts, and patent lapses to build a map of **what not to try, and why**. Then cross-reference
against new hypotheses.

**Why it is tractable:** it is a retrieval-and-synthesis problem over structured + semi-structured
text. No wet lab. No new data. And it is the one thing a model can do at a scale no human team can.

**Honest risk:** this is exactly where my WS13 failed — a query that could not see the relevant
literature returned zero and I reported it as "novel." Done carelessly, negative-space mapping
produces confident garbage. It must be built with the discipline this repo now has: positive
controls, pathway-level queries, and the assumption that a null means "my query is wrong" until
proven otherwise.

### 2. Reproducibility auditing at scale

**The gap:** a large fraction of published cancer biology does not reproduce. Retraction rates are
rising. Nobody has the labour to check.

**What a model can do:** take a paper's methods + deposited data, re-run the analysis, and report
whether the numbers come back. This repo has a working version of that machinery (WS19: 4 of 4
workstreams reproduce, three byte-identically).

**Why it matters more than another target:** every false finding that survives into the literature
costs other labs years. Killing bad findings is leverage on everyone else's work.

**This is the one thing I have actually built here that has value beyond this repo.**

### 3. Protein and binder design — the genuine frontier

**The gap:** most "undruggable" targets are undruggable because no small molecule fits. Biologics,
degraders and molecular glues need designed binders.

**What a model can do:** structure prediction and de novo binder design are the areas where AI has
already produced real, wet-lab-validated results — not speculation. This is the strongest evidence
that the approach works, and it is not what I was doing.

**Honest limit:** design is not validation. A designed binder still needs synthesis and assay. But
the design step is where the model's comparative advantage is largest, because it is a search problem
over a space too large for humans.

### 4. Mining data nobody has mined

**The gap:** enormous public archives sit under-analysed — raw sequencing from studies whose authors
asked one question and stopped, imaging with no computational follow-up, patient records with
unexploited structure.

**What a model can do:** ask questions of data that already exists but was never interrogated for
that question.

**Honest limit:** this is what I did, and it produced nothing novel — because the well-analysed
datasets (DepMap, TCGA) are exactly the ones everyone mines. The value is in the *un*-analysed
archives, not the popular ones.

### 5. Trial design and patient stratification

**The gap:** many oncology trials fail on patient selection, not on drug mechanism.

**What a model can do:** identify which biomarker-defined subgroup would have shown a signal in a
failed trial — a re-analysis question, not a new-experiment question.

**Honest limit:** needs access to individual patient data, which is usually controlled.

---

## What does not work, stated plainly

- **"Find a novel target from public data."** The space is saturated and the literature is enormous.
  You will re-derive something from 2015 and not know it. I did exactly this.
- **Reasoning from pathway overlap to mechanism.** CTE tau and p53 both aggregate; that does not mean
  they interact. WS8 measured the direct query: **zero** papers connect them. An unassigned density
  is not evidence for any particular occupant.
- **Confounding-blind epidemiology.** WS7: every contact-sport cancer deficit was healthy-worker
  effect plus smoking. The one estimate that survived pointed the *opposite* way to the hypothesis.
- **Confident synthesis without a positive control.** My WS13 query returned zero and I called it
  novel. A null is meaningless unless you have shown the search can find something.

---

## What I would build next, if the goal is a real contribution

Not another target list. Three things, in order:

1. **A negative-results index** for cancer: what has been tried, in what context, and why it stopped.
   Structured, queryable, with sources. This is the single highest-leverage unbuilt thing.

2. **A reproducibility harness** generalised beyond this repo: point it at a paper, get a verdict on
   whether the analysis reproduces. The machinery exists here (WS19, `check_ws_result_provenance.py`).

3. **A design-to-assay pipeline** for one specific, well-chosen target — where the model designs and
   a collaborator assays. That is the only path from computation to biology, and it requires a wet
   lab partner. No amount of further analysis substitutes for it.

---

## The thing worth saying plainly

You are right that there is a way. It is not "analyse public data harder." I tried that for 25
workstreams and produced a well-audited null result.

The way is: **pick one narrow question, do the literature work properly so you know it is actually
open, design something, and get it into a wet lab.** The model's job is the first three. The fourth
needs a human with a pipette and a collaborator with an IRB.

What this repository has that is genuinely useful is not a target. It is **the discipline** — the
positive controls, the retraction habit, the reproducibility harness, the refusal to call a null a
finding. That discipline is what makes the other three things safe to attempt.

Twenty-five workstreams of "this is not true" is not a failure. It is the precondition for trusting
anything that comes next.
