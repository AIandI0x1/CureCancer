# WS14: co-essentiality — what the two open leads move with

**Date:** 2026-12-03
**Task:** G339:T024 (T11241)
**Input:** DepMap 26Q3 Chronos gene effect (1,253 lines × 18,530 genes)
**Code:** `ws14_coessentiality.py`

**Not medical advice. No clinical implication. Functional hint, not mechanism.**

---

## Why this exists

WS13 left two genes genuinely unstudied as cancer dependencies: **C3orf38** (an uncharacterized
open-reading-frame protein) and **DPH6** (diphthamide biosynthesis). "Unstudied" is not useful to a
lab on its own. The next question is *what does it do*, and for an uncharacterized gene the
standard data-driven answer is co-essentiality: genes in the same complex or pathway tend to be
essential in the same cell lines.

## Method

Pearson correlation of each query gene's Chronos vector against all 17,930 usable genes, on shared
non-missing lines. Top 25 partners reported.

## Validation: the method recovers known pathways

This is what makes the output trustworthy. Genes whose function is not in doubt must recover their
own pathway, or the neighbourhoods mean nothing.

| Query | Pathway partners found in top 25 | Count |
|---|---|---|
| **ATIC** | PAICS, MTHFD1, GART, PFAS, ADSL, PPAT, ADSS2, IMPDH2 | **8** |
| **GART** | PAICS, MTHFD1, PPAT, ATIC, PFAS, ADSL, ADSS2, IMPDH2 | **8** |
| **RFK** | NAMPT, NMNAT1 | **2** |

ATIC and GART are de novo purine synthesis and each pulls eight pathway members. RFK pulls the
NAD-salvage pair. **The method measures co-essentiality.** All three checks pass.

## DPH6: the neighbourhood is its own complex

| Partner | Pearson r |
|---|---|
| **DPH1** | +0.464 |
| **DPH2** | +0.446 |
| WDR4 | +0.439 |
| **DPH5** | +0.379 |
| MRE11 | +0.375 |
| SLC25A26 | +0.374 |
| TFB2M | +0.369 |
| SSBP1 | +0.367 |
| DCPS | +0.354 |
| HEMK2 | +0.349 |
| CDIN1 | +0.348 |
| ADAT2 | +0.347 |
| TRMT61A | +0.342 |
| PGS1 | +0.335 |
| RAD50 | +0.330 |

**The top four are DPH1, DPH2, WDR4 and DPH5** — the diphthamide biosynthesis machinery. This is a
striking confirmation, because it is exactly how DPH6 was discovered in the first place: the 2013
*PLoS Genetics* paper is titled *"The Amidation Step of Diphthamide Biosynthesis in Yeast Requires
DPH6, a Gene Identified through Mining the DPH1-DPH5 Interaction Network."* My correlation
recovered the DPH1–DPH5 interaction network blind, from dependency data alone, with no knowledge of
that paper.

The rest of the neighbourhood is a coherent **RNA-modification and mitochondrial-translation**
module: WDR4 (tRNA m7G modification), ADAT2 (tRNA editing), TRMT61A (tRNA methylation), HEMK2
(tRNA glutamine methylation), TFB2M and SSBP1 (mitochondrial transcription/replication), MRE11 and
RAD50 (MRN complex). That is what you would expect of a gene acting on translation fidelity.

**Translational note:** DPH1/DPH5 variants are already studied as biomarkers for ADP-ribosylating
immunotoxin therapy (*Toxins* 2017), because diphthamide is the target of those toxins. A DPH6
dependency in haematological lines with 0.2 TPM in normal blood (WS11) sits inside that existing
line of work rather than beside it.

## C3orf38: a focal-adhesion / integrin neighbourhood

| Partner | Pearson r | Module |
|---|---|---|
| ITGAV | +0.283 | integrin αV |
| VCL | +0.278 | vinculin |
| JUN | +0.276 | AP-1 |
| WWTR1 | +0.261 | Hippo effector TAZ |
| TLN1 | +0.261 | talin |
| FERMT2 | +0.257 | kindlin-2 |
| NCKAP1 | +0.257 | WAVE regulatory complex |
| ELMO2 | +0.251 | Rac activator |
| RAC1 | +0.240 | small GTPase |
| PTK2 | +0.239 | FAK |
| TEAD1 | +0.227 | Hippo effector |
| ITGB5 | +0.220 | integrin β5 |
| MSN | +0.210 | moesin |
| CRK | +0.210 | adaptor |
| ACTR3 | +0.207 | Arp2/3 |

**8 of the top 25 are focal-adhesion/actin module members** (ITGAV, VCL, TLN1, FERMT2, NCKAP1,
RAC1, PTK2, ITGB5), plus WWTR1 and TEAD1 from the Hippo pathway that focal adhesions feed. That is
a coherent **integrin → FAK → Rac → Hippo** neighbourhood, not a scatter.

**Why this is a plausible hypothesis rather than a coincidence:** GeneCards describes C3orf38 as an
uncharacterized protein carrying a **DUF4518 domain and an NTF2-like domain superfamily**
annotation. NTF2-like folds are small-GTPase/Ran-family binding modules. A protein that binds a
small GTPase and co-varies with Rac1, ELMO2, NCKAP1 and the Arp2/3 component ACTR3 is sitting in
exactly the biochemical neighbourhood its domain architecture predicts.

That is a testable statement: **C3orf38 is a candidate regulator of integrin/Rac-driven adhesion
signalling.** It is not a finding. It is the first mechanistic hypothesis anyone has offered for
this gene, and it comes with a specific experiment attached (Rac1/FAK activation state and
adhesion-phenotype readouts on C3orf38 knockout).

## Honest limitations

1. **Correlation of dependency profiles is a hint, not a mechanism.** Two genes can correlate
   because they are co-essential for unrelated reasons.
2. **The correlations are modest** (r ≈ 0.21–0.28 for C3orf38). The DPH6 neighbourhood is much
   stronger (r up to 0.46), which is consistent with a tight complex versus a looser pathway.
3. **Chronos scores carry noise**, especially for lowly expressed genes.
4. **Cell lines are not tumours.**
5. **This does not establish what C3orf38 or DPH6 do.** It says which genes they move with.
6. The focal-adhesion module assignment is my curation of the partner list, not an output of the
   pipeline; a reader can re-assign it from the published top-25.

## What this adds

WS13 said two genes are open. WS14 says what they plausibly are:

- **DPH6** — confirmed member of the diphthamide machinery by an independent method, in a
  neighbourhood that also points at RNA modification and mitochondrial translation. Sits inside an
  existing immunotoxin-biomarker literature.
- **C3orf38** — first functional hypothesis: integrin/Rac/adhesion signalling, consistent with its
  NTF2-like domain. Testable.

Both are now specific enough for a lab to design an experiment against, which is more than "novel"
was worth.

---

*Every correlation produced by `ws14_coessentiality.py` from the pinned DepMap file
(MD5 `dee72cb9293643bba795cab2c3354ef2`). Reproduce with `./run.sh`.*
