# WS10: lineage-resolved selective dependencies

**Date:** 2026-12-03
**Task:** G339:T020 (T11230)
**Inputs:** DepMap 26Q3 Chronos gene effect (1,253 lines × 18,530 genes) + Sanger Cell Model Passports model list
**Code:** `ws10_lineage_resolved.py`

**Not medical advice. No clinical implication. Target-discovery analysis, not a therapy.**

---

## What this closes

WS9 ranked genes by selective essentiality but could not say *which cancer type* a dependency
belongs to, because DepMap's `Model.csv` sits behind the portal's Cloudflare gate. That gap is
now closed from a different open source.

**The join:** Sanger Cell Model Passports `model_list_latest.csv.gz` carries a `BROAD_ID` column
holding the ACH identifier, alongside `tissue` and `cancer_type`.

| | |
|---|---|
| DepMap lines | 1,253 |
| Joined to CMP | **1,035 (82.6%)** |
| Distinct tissues | 28 |
| Lineages with ≥8 lines | 21 |

## The validation: known lineage dependencies land in the right tissue

This is the test that makes the join trustworthy. Each gene below was flagged by WS9 *without*
lineage information; the lineage was assigned here blind:

| Gene | Top lineage | k/n | Fraction | p (Bonferroni) | Published expectation |
|---|---|---|---|---|---|
| **HNF1B** | **Kidney** | 19/30 | 0.63 | 3.9e-12 | ccRCC lineage dependency (Patel et al., *Cancer Discovery* 2022) |
| **RFK** | **Haematopoietic and Lymphoid** | 70/123 | 0.57 | 3.0e-21 | Haematological/AML dependency (*Blood* 2024, 144 Suppl 1:626) |
| **KLF5** | **Large Intestine** | 28/51 | 0.55 | 2.4e-09 | Squamous and GI epithelial (*Cancer Research* 2021) |
| **CBFB** | **Haematopoietic and Lymphoid** | 82/123 | 0.67 | 1.6e-54 | Core-binding-factor AML, CBFB-MYH11 inv(16) |
| **IRS2** | **Peripheral Nervous System** | 25/36 | 0.69 | 1.0e-12 | — |
| **ZEB2** | **Skin** | 28/57 | 0.49 | 8.8e-13 | EMT transcription factor |

HNF1B → kidney and RFK → haematopoietic are the two that matter: both were predicted from
literature *before* this join ran, and both came out in exactly the right tissue. That is
independent confirmation of the method, not a restatement of it.

## The haematopoietic cluster is a pathway, not an artifact

Fifteen of the top 25 genes enrich in Haematopoietic and Lymphoid. That density is suspicious
enough to check, so I did:

**It is not a technical shift.** Mean global gene effect per line is flat across every lineage
(all ≈0.0000, range −0.0002 to +0.0002). No lineage carries a systematically stronger or weaker
essentiality burden.

**It is a coherent pathway.** The enriched genes are nucleotide and one-carbon metabolism:

| Gene | Role | k/n | p (Bonferroni) |
|---|---|---|---|
| ATIC | de novo purine synthesis (IMP → AMP/GMP) | 76/123 | 1.8e-25 |
| GART | de novo purine synthesis (second step) | 73/123 | 2.0e-24 |
| MTHFD1 | one-carbon metabolism, feeds purine synthesis | 65/123 | 6.9e-24 |
| RFK | riboflavin → FMN/FAD | 70/123 | 3.0e-21 |
| NMNAT1 | NAD synthesis | 81/123 | 2.4e-42 |
| CBFB | core-binding factor | 82/123 | 1.6e-54 |

This matches published work: de novo purine synthesis is an established AML vulnerability
(Yamauchi et al., *Blood* 2021, PMID 34344987 — genome-wide CRISPR screen in AML identifying
PAICS in the same pathway; and nucleotide-metabolism targeting is an active AML strategy).

So the cluster is the method recovering a real, known pathway from the data, at pathway
resolution rather than single-gene resolution.

## What is genuinely open

| Gene | Top lineage | k/n | Fraction | p (Bonferroni) |
|---|---|---|---|---|
| **C3orf38** | **Central Nervous System** | 33/82 | 0.40 | 1.2e-09 |
| ARHGEF7 | Head and Neck | 31/57 | 0.54 | 6.7e-09 |
| FADD | Esophagus | 18/32 | 0.56 | 1.4e-08 |
| STAMBP | Head and Neck | 26/57 | 0.46 | 1.8e-06 |

**C3orf38 is the lead worth someone's time.** It ranks 20th of 18,530 genes for selective
essentiality in WS9, and here it enriches in central nervous system lines at 33 of 82 (40%,
p=1.2e-09). It is an uncharacterized open-reading-frame protein (DUF4518, NTF2-like domain).
The literature I could find: it was identified in a 2007 apoptosis-regulator screen
(PMID 17464193), and non-canonical ORFs are an emerging cancer-dependency class
(*Nature Structural & Molecular Biology* 2023). I found no published cancer dependency study
specific to C3orf38.

That is a hypothesis. It would need validation in primary tumours, normal-tissue toxicity data
and a mechanism before it means anything.

## Honest limitations

1. **82.6% join coverage.** The unjoined 17.4% are excluded, which can bias lineage sizes. A line
   missing from CMP is missing from this analysis.
2. **Vocabulary mismatch.** CMP `tissue` is coarser than DepMap's Oncotree lineage. "Central
   Nervous System" pools glioblastoma, astrocytoma and others; a dependency specific to one of
   those would be diluted here.
3. **Enrichment is concentration, not mechanism.** A lineage-enriched dependency says where the
   effect is, not why.
4. **Cell lines are not tumours.** No stroma, no immune context, no normal-tissue toxicity.
5. **Bonferroni across 21 lineages is conservative**; some real lineage effects may be masked.
6. Not medical advice, no clinical implication.

## What would make this actionable

Sub-lineage resolution (Oncotree codes rather than tissue) plus normal-tissue expression data
(GTEx) would turn "CNS-enriched" into "this subtype, with this therapeutic window". That is the
next step and it needs no new gate: both sources are open.

---

*Every number produced by `ws10_lineage_resolved.py` from the pinned DepMap file
(MD5 `dee72cb9293643bba795cab2c3354ef2`) and the CMP model list. Reproduce with `./run.sh`.*
