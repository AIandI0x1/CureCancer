# WS9: selective cancer dependencies from DepMap 26Q3

**Date:** 2026-12-03
**Task:** G339 (new workstream WS9)
**Dataset:** DepMap Public 26Q3, Chronos gene effect — **1,253 cell lines × 18,530 genes**
**Source:** figshare article 35199892, `gene_effect.csv`, 447,458,513 bytes, MD5 `dee72cb9293643bba795cab2c3354ef2` (matches figshare's published hash), SHA256 `bcdcd3c13574313e80e8875444ccbe4c5f52babe4ed9eafa99ee98c7231b2599`
**Code:** `ws9_selective_dependencies.py`, `ws9_validation.py`

**Not medical advice. No clinical implication. This is a target-discovery filter, not a therapy.**

---

## What this does

Asks the question cancer target discovery actually asks: **which genes are strongly essential
in a subset of cancer cell lines and inert in the rest?** A gene that kills every line is
pan-essential — a toxicity target, useless without harming normal tissue. A gene that kills only
some lines is a *selective* dependency, and that is where targets come from.

Method: drop pan-essential genes, then score each remaining gene on effect size in responsive
lines × separation between the essential and non-essential modes × a prevalence weight that
peaks at ~15% of lines and falls to zero at both extremes.

## The validation, because a ranking is worthless without it

Three checks, all run in `ws9_validation.py`:

**Check 1 — filter separation: PASS**
The 939 genes removed as pan-essential have mean effect −1.485 and are dependent in 93.2% of
lines; the 17,591 retained have mean effect +0.083 and 3.7%. Gap of 1.567 in mean effect and
0.895 in dependent fraction. The filter separates cleanly.

**Check 2 — recovery of published lineage dependencies: PASS**
Of 31 genes with literature-cited lineage-specific cancer dependencies, **29 appear in the top
60**. Each is cited to a specific paper in the script. The two strongest:

- **HNF1B** (rank 23, 9.0% of lines, effect −1.378 — the largest effect size in the top 40).
  Published: ccRCC lineage dependency, Patel et al., *Cancer Discovery* 2022; and dimethyl
  fumarate degrades HNF1B and suppresses ccRCC (PMC11802756).
- **RFK** (rank 38, 19.2% of lines — highest prevalence in the top 40). Published: DepMap
  analysis identified riboflavin kinase as a **hematological** cancer dependency, with
  non-hematological cells unperturbed (*Blood* 2024, 144 Suppl 1:626).
- **KLF5** (rank 2, 15.5% of lines). Published: selectively essential in squamous and GI
  epithelial cancers, ~22.5% of lines (*Cancer Research* 2021, PMID 33115806).
- **CBFB** (rank 4, 12.5%). Published: core-binding-factor AML, CBFB-MYH11 inv(16).

**Check 3 — null calibration: PASS**
Against a column-shuffled null (n=29 sampled genes, mean score 0.470, p95 1.360, max 1.559), the
observed top-60 minimum is **2.083** and median **2.249**. The entire top 60 clears the null
maximum. The ranking is not an artifact of the score formula.

**All three checks pass.** That is what licenses reading the unstudied candidates.

## The ranking

| Rank | Gene | Frac. essential | n lines | Effect in responsive | Separation (SD) |
|---|---|---|---|---|---|
| 1 | NMNAT1 | 0.158 | 198 | −1.049 | 3.11 |
| 2 | KLF5 | 0.155 | 194 | −1.015 | 2.95 |
| 3 | ELMO2 | 0.149 | 187 | −0.835 | 3.44 |
| 4 | CBFB | 0.125 | 157 | −1.065 | 3.13 |
| 5 | ATP1B3 | 0.163 | 204 | −0.931 | 3.01 |
| 6 | MTHFD1 | 0.153 | 192 | −0.769 | 3.43 |
| 7 | TUBB4B | 0.148 | 186 | −0.984 | 2.67 |
| 8 | STAMBP | 0.168 | 211 | −0.876 | 3.19 |
| 9 | CYB5B | 0.140 | 175 | −0.920 | 3.05 |
| 10 | STX4 | 0.169 | 212 | −0.849 | 3.24 |
| … | | | | | |
| 23 | HNF1B | 0.090 | 113 | **−1.378** | 3.15 |
| 38 | RFK | 0.192 | 241 | −0.762 | 3.43 |

Full top 60 with all statistics: `ws9_selective_dependencies.json`.

## Candidates worth follow-up

31 of the top 60 are not in my curated known list. The ones with the strongest combination of
effect size, prevalence and separation:

| Gene | Frac. | Effect | Separation | Note |
|---|---|---|---|---|
| C3orf38 | 0.143 | −0.806 | 3.09 | Uncharacterized protein (DUF4518, NTF2-like); GeneCards links it to apoptotic regulation. No cancer dependency study found. |
| POLE3 | 0.140 | −0.852 | 2.83 | DNA polymerase epsilon subunit 3; chromatin replication. |
| KNTC1 | 0.158 | −0.744 | 3.07 | Kinetochore-associated, mitotic checkpoint. |
| PDS5A | 0.167 | −0.853 | 2.77 | Cohesin-associated; sister chromatid cohesion. |
| ZEB2 | 0.118 | −0.842 | 3.45 | EMT transcription factor; highest separation in the set. |
| MARCHF5 | 0.202 | −0.913 | 2.96 | Mitochondrial E3 ligase; highest prevalence among unstudied. |
| EGFR | 0.115 | −0.958 | 3.03 | Known oncogene, recovered blind — a further sanity check. |

**C3orf38 is the most interesting**: an uncharacterized open-reading-frame protein that ranks 20th
of 18,530 genes for selective essentiality, with no published cancer dependency study
that I could find. That is a hypothesis, not a finding. It would need validation in primary
tumours, normal-tissue toxicity data and a mechanism before it means anything.

## Data integrity note

The first download of `gene_effect.csv` was corrupted: two overlapping curl processes wrote the
same path, producing a 452,717,777-byte file against figshare's stated 447,458,513 bytes. The
SHA256 pin in `run.sh` caught it. **Every number in this document was recomputed from a clean
re-download whose MD5 matches figshare's published `dee72cb9293643bba795cab2c3354ef2`.** The
corrupted file had 1,268 rows where the true file has 1,253; the earlier figures are discarded.
The ranking was stable across the correction (same top genes, shifts of 1–3 ranks), which is
reassuring but not a substitute for the clean run.

## Honest limitations

1. **No lineage annotation.** `Model.csv` sits behind the DepMap portal Cloudflare gate, which
   this session could not pass. So no tissue-specific claim is made for any gene. A gene scoring
   high here may be essential in one lineage and inert in another; that is exactly what the
   lineage metadata would resolve.
2. **Cell lines are not tumours.** No stroma, no immune context, no normal-tissue toxicity.
3. **Recovering known genes validates the method, not any individual unstudied candidate.**
4. **Chronos scores carry noise**, especially for lowly expressed genes. Separation SD is
   reported so a reader can judge.
5. The curated known list is my reading of published literature verified by web search on
   2026-12-03. It is not exhaustive, and its size affects Check 2.

## What would make this actionable

Lineage annotation joined to these scores would turn "selective in 15% of lines" into "selective
in this cancer type", which is the form a target actually takes. That is the single highest-value
next step and it is blocked only on the portal gate, not on method.

---

*Every number produced by the two committed scripts from the pinned figshare file. Reproduce with
`./run.sh`.*
