# WS23: the novelty audit was wrong, and the lead is not novel

**Date:** 2026-12-03
**Task:** G339:T035 (T11267)
**Code:** `ws23_novelty_pathway.py`
**Artifact:** `ws23_novelty_pathway.json`

**Not medical advice. No clinical implication.**

---

## What happened

WS13 concluded that **DPH6 was NOVEL** with "0 published dependency studies." That verdict was
carried into FINDINGS.md as a filter DPH6 *passed*, and it is one of the reasons the DPH6 thread
survived.

**It was wrong.** Not slightly wrong: the query was structurally incapable of finding the relevant
literature.

WS13's query:

```
DPH6 AND (dependency OR essential OR CRISPR) AND cancer
```

PubMed returns **0** for that. The same question one level up:

```
diphthamide AND (dependency OR essential) AND cancer
```

returns **11**. The papers that matter name the *pathway*, not the gene symbol. A gene-symbol query
cannot see them, and WS13 reported the zero as if it meant "nothing exists" rather than "my query
found nothing."

## The result across all seven "novel" genes

| Gene | narrow (gene) | pathway | therapy | Verdict |
|---|---|---|---|---|
| **DPH6** | 0 | **11** | **125** | **PRIOR ART AT PATHWAY LEVEL** |
| DPH3 | 1 | 11 | 125 | PRIOR ART |
| C3orf38 | 1 | 1 | 0 | PRIOR ART |
| DARS2 | 3 | 1 | 9 | PRIOR ART |
| ATP1B3 | 5 | 478 | 1183 | PRIOR ART |
| KNTC1 | 8 | 769 | 67 | PRIOR ART |
| CENPP | 4 | 1246 | 165 | PRIOR ART |

**Six of the seven are prior art. The seventh cannot be tested, and saying so is the honest verdict.**

A reviewer caught that C3orf38's "pathway" was mapped to `C3orf38` — its own gene symbol — so the pathway query
was a byte-for-byte duplicate of the gene query and carried no independent information. Its single hit
(PMID 36003381) is the TMB risk model that WS13 itself classified as **TANGENTIAL, not a dependency study**.
The old code nevertheless returned `PRIOR ART` with the note *"the gene symbol itself returns dependency
literature"*, which the artifact's own `top_titles` refute.

**C3orf38 has no defined pathway.** Three papers mention it (PMID 36003381 TMB risk model, 34139469
ketogenic-diet methylome, 19347865 older) and none assigns it to a pathway or process. The mapping is now
`None`, the pathway arm is **skipped and recorded as skipped**, and the verdict reads:

> **NO PATHWAY DEFINED — GENE ARM HAS HITS**

That is deliberately weaker than `NOVEL`: the pathway question is *unanswered*, not answered negatively.
The old `PRIOR ART` label overreached in the other direction, on evidence that did not support it.

The other six verdicts are unchanged and their counts reproduce exactly: DPH6 0/11/125, DPH3 1/11/125,
DARS2 3/1/9, ATP1B3 5/478/1183, KNTC1 8/769/67, CENPP 4/1246/165.

## The paper that ends the DPH6 thread

**PMID 31437130** — *"DNA methyltransferase inhibition overcomes diphthamide pathway deficiencies
underlying CD123-targeted treatment resistance."* **J Clin Invest 2019;129(11):5005-5019.**
Togami et al., Dana-Farber / Broad / Brigham / Stemline.

From the abstract, verbatim:

> "Tagraxofusp (SL-401) is a CD123-targeted therapy consisting of interleukin-3 fused to a truncated
> diphtheria toxin payload. Factors influencing response to tagraxofusp other than CD123 expression
> are largely unknown. We interrogated tagraxofusp resistance in patients and experimental models
> and found that it was **not associated with CD123 loss**. Rather, resistant AML and BPDCN cells
> frequently acquired **deficiencies in the diphthamide synthesis pathway**, impairing tagraxofusp's
> ability to ADP-ribosylate cellular targets. Expression of **DPH1** ... was reduced by DNA CpG
> methylation in resistant cells. Treatment with the DNA methyltransferase inhibitor **azacitidine
> restored DPH1 expression and tagraxofusp sensitivity.**"

Compare that to what I proposed this session:

| My WS20 / protocol claim | Published in 2019 |
|---|---|
| Two gates: CD123 expression **and** intact diphthamide pathway | Same two factors, named explicitly |
| Receptor mRNA is not the whole story | "not associated with CD123 loss" — resistance is pathway-level |
| DPH1 methylation as the resistance mechanism | Same, by name |
| Azacitidine rescue as mechanistic confirmation | Same, and taken into a phase 1 trial |
| ADP-ribosylation assay as a readout | Same, developed and called a candidate biomarker |

**Every element of my "novel" protocol was published seven years ago, by a better-resourced group,
with patient-derived xenografts and a clinical trial.** I proposed a wet-lab experiment that has
already been run.

## The other 2026 paper

**PMID 41838915** — *"Lethal toxin-equipped effector cells for the potential treatment of cancer."*
**PNAS 2026;123(12):e2506991123.** Pearlman et al., Vogelstein/Kinzler lab, Johns Hopkins.

> "Resistance to immunotoxins was achieved by knockout of genes in the **diphthamide biosynthesis
> pathway (DPH1-4)** required for the posttranslational modification of eEF2 that is the target of
> ADPRTs."

This is the pathway being used as an engineering tool in 2026, in a PNAS paper from one of the most
cited cancer genetics labs in the world.

And **PMID 42685085** (PNAS 2026, Elledge lab) reports "a dependency on the diphthamide synthesis
pathway to maintain translational fidelity amid a KRAS-induced hypertranslational state."

## What this means for the DPH6 lead

**The DPH6 thread is closed as a novelty claim.** It is not closed as a *measurement*: the 2.37×
haematopoietic enrichment (95% CI [1.70, 3.13]) and the 90% pathway-specificity result (WS22) are
still true statements about DepMap 26Q3. They are simply not new, and they are not a discovery.

The honest summary: **I spent this session re-deriving, from public data and with worse tools, a
result that a Harvard/Broad team published in J Clin Invest in 2019 and carried into a clinical
trial.** The computational work was sound. The novelty framing was not.

## Why the error happened, stated plainly

WS13's method section already carried the warning, and I did not act on it:

> "Absence of a dependency study is not [proof of novelty]"

The limitation was written down and then ignored when the zero was reported as a pass. A caveat that
does not change the verdict is decoration.

The deeper error is scope: I asked a gene-level question and reported a gene-level answer, for a
biology that is pathway-level. The query was narrow because I framed the hypothesis around a gene
symbol that DepMap happened to rank highly, not around the mechanism.

## Honest limitations of this audit

1. **PubMed abstracts only.** A paper discussing the pathway without naming it in the abstract is
   still missed. The counts here are lower bounds.
2. **Counts are not relevance.** A hit may be tangential; a zero may reflect indexing.
3. **Pathway-level prior art does not mean the specific gene-level claim was tested.** It means the
   surrounding claim was, which is enough to remove the word "novel."
4. **This audit cannot tell whether a paper agrees with me**, only that it exists. For PMID 31437130
   I read the abstract and it plainly does.
5. Cell lines are not tumours. Not medical advice.

## What should change in the record

- FINDINGS.md's DPH6 filter table must show **Novelty: FAILED**, not passed.
- The novelty row in the lead table must be struck through, as the rank row already is.
- `PROTOCOL-DPH6-tagraxofusp.md` must be marked as **already executed in the literature**, not
  proposed.
- WS13's verdict must be superseded, with the reason recorded.

---

*Every count in this document is produced by `ws23_novelty_pathway.py` against NCBI E-utilities and
stored in `ws23_novelty_pathway.json`. Reproduce with `./run.sh`.*
