# Wet-lab protocol: does DPH6 dependency predict tagraxofusp sensitivity?

**Status:** ⚠️ **ALREADY EXECUTED IN THE LITERATURE — DO NOT RUN THIS AS A NOVEL STUDY.**

**Retracted as a novel proposal on 2026-12-03 by WS23.** Every element of this design was published
in **J Clin Invest 2019;129(11):5005-5019 (PMID 31437130)**, Togami et al., Dana-Farber/Broad/
Brigham/Stemline: CD123 expression plus intact diphthamide pathway as the two determinants of
tagraxofusp response, DPH1 CpG methylation as the resistance mechanism, azacitidine restoring
sensitivity, an ADP-ribosylation assay as a candidate biomarker, and patient-derived xenografts
supporting the combination, which went on to a phase 1 trial.

This document is retained as a record of what this repository proposed and why it was wrong, not as
a protocol to execute. See `ws23/WS23-RESULT.md` and the retraction in `FINDINGS.md` §2.5b.
**Derived from:** WS20 (two-gate candidate set), WS16/WS22 (DPH6 enrichment and specificity), WS21 (bootstrap), WS17 (failed proxy).
**Not medical advice. Not a treatment recommendation.**

---

## The hypothesis under test

WS16/WS22 established that **DPH6 dependency is 2.37× enriched in haematopoietic lines (95% CI
[1.70, 3.13]) and 90% of that effect survives controlling for the other five diphthamide-pathway
genes.** WS20 then identified 15 lines that clear both mechanistic prerequisites for a
CD123-targeted diphthamide-dependent toxin: receptor expression (gate 1) and pathway dependency
(gate 2).

WS17 tried to test the sensitivity inference with a small-molecule proxy and **failed** — the eEF2
compound went the wrong way. So the inference is untested.

**This protocol tests it directly.** The prediction, stated before the experiment:

> Lines that are DPH6-dependent will be **more** sensitive to tagraxofusp than lines that are
> CD123-positive but DPH6-independent, at matched receptor density.

If that is false, the DPH6 thread is closed and should be recorded as such.

## The 15 lines, with both gates measured

| Cell line | Cancer type (CMP) | IL3RA | DPH pathway |
|---|---|---|---|
| EOL-1 | Acute Myeloid Leukemia | 7.04 | −0.719 |
| OCI-AML2 | Acute Myeloid Leukemia | 6.67 | −0.559 |
| NALM-6 | B-Lymphoblastic Leukemia | 5.49 | −0.622 |
| NB-4 | Acute Myeloid Leukemia | 5.47 | −0.530 |
| ES-2 | Ovarian Carcinoma | 5.20 | −0.532 |
| IGR-1 | Melanoma | 5.10 | −0.602 |
| SU-DHL-8 | B-Cell Non-Hodgkin's Lymphoma | 5.06 | −0.507 |
| BICR 56 | Head and Neck Carcinoma | 5.06 | −0.533 |
| RD-ES | Ewing's Sarcoma | 5.04 | −0.504 |
| MIA PaCa-2 | Pancreatic Carcinoma | 5.03 | −0.569 |
| RCH-ACV | B-Lymphoblastic Leukemia | 5.01 | −0.778 |
| SK-N-AS | Neuroblastoma | 4.94 | −0.771 |
| T3M-4 | Pancreatic Carcinoma | 4.93 | −0.503 |
| A3/KAW | B-Cell Non-Hodgkin's Lymphoma | 4.93 | −0.616 |
| CAL-51 | Breast Carcinoma | 4.87 | −0.768 |

**Seven are haematopoietic**, six of them in the top six by receptor expression. That ordering came
from receptor expression alone, with no lineage label used to select them.

## Design

**Arm A — the test (n=15).** The lines above.

**Arm B — the discriminating controls (n≥6).** CD123-high but DPH-pathway-**independent** lines, drawn
from the 113 in the `cd123_only` cell of the WS20 contingency table. These are the lines that
separate "receptor is enough" from "receptor plus intact pathway is required." Without this arm the
experiment cannot distinguish the two hypotheses.

**Arm C — negative control (n≥4).** CD123-low, pathway-independent lines. Should be insensitive.

**Critical control — DPH1 rescue.** In Arm A lines, DPH1 is silenced by CpG methylation in published
resistance work (*J Clin Invest* 2019, PMID 31437130). Pre-treating with azacitidine restores DPH1
and re-sensitises. If tagraxofusp sensitivity in Arm A is **reversed by azacitidine**, that is
mechanistic confirmation that the effect runs through diphthamide rather than through receptor
density.

## Readouts, in order of what would change my mind

1. **IC50 / AUC across a 9-point dose curve**, 72 h, CellTiter-Glo. Primary endpoint.
2. **Surface CD123 by flow cytometry.** mRNA is not protein; WS20 measured transcript only. A line
   with high IL3RA transcript and no surface protein is a false positive in the candidate set, and
   this readout tells us how many there are.
3. **Diphthamide-eEF2 ADP-ribosylation assay** on treated lysates. This is the direct
   mechanism readout: is the payload actually modifying eEF2?
4. **DPH6 protein level** (Western) to confirm dependency tracks expression.

## What would falsify the prediction

- Arm A and Arm B IC50s overlap → receptor density is the whole story, pathway dependency adds
  nothing. **DPH6 thread closed.**
- Azacitidine does not reverse sensitivity → the effect is not diphthamide-mediated.
- Surface CD123 is absent in most Arm A lines → the WS20 candidate set is largely transcript
  artefact, and the two-gate filter needs a protein-level gate.

## Honest limits of this design

1. **Cell lines are not tumours.** Even a clean result here does not predict patient response.
2. **n=15 is small.** This is a screen, not a confirmatory trial.
3. **Tagraxofusp is approved for BPDCN**, a rare disease; the haematopoietic lines here are AML and
   B-ALL, which are different contexts. A positive result would not extend the label.
4. **The 2012 CCLE expression vintage** behind IL3RA may not match current surface phenotyping.
5. **Azacitidine is not a clean tool** — it changes methylation genome-wide, so reversal is
   consistent with the diphthamide mechanism but not exclusive to it.

## Why this document exists

Twenty-two computational workstreams produced a candidate set and a hypothesis. The next step needs
wet lab, which this repository cannot do. Writing the protocol down means the work is executable by
someone who can, rather than ending as a ranked list with no handoff.

The prediction is stated before the data, which is the only way the result can mean anything.
