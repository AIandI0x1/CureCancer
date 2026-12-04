# WS9: selective cancer dependencies from DepMap 26Q3

Which genes are strongly essential in a **subset** of cancer cell lines and inert in the rest?
That is the question cancer target discovery actually asks. A gene that kills every line is
pan-essential (a toxicity target); a gene that kills only some lines is a *selective* dependency,
and that is where targets come from.

Dataset: **DepMap Public 26Q3 Chronos gene effect**, 1,253 cell lines × 18,530 genes, from
figshare article 35199892 (`gene_effect.csv`, 447,458,513 bytes, SHA256
`bcdcd3c13574313e80e8875444ccbe4c5f52babe4ed9eafa99ee98c7231b2599`).

**Correction (2026-12-04).** This line previously said **1,268** cell lines and cited SHA256
`e1fa03bf…`. Both were wrong. 1,268 was the row count of a **corrupted download** that was caught and
replaced; the verified file has 1,253 lines and hashes to `bcdcd3c1…`, which is the SHA the other
eleven workstreams cite. The 1,268 figure is documented as discarded in `WS9-RESULT.md` line 100 —
this README simply never got the correction.

Full write-up: [`WS9-RESULT.md`](WS9-RESULT.md). Machine-readable: [`results_ranking.json`](results_ranking.json), [`results_validation.json`](results_validation.json).

## Reproduce

```bash
./run.sh
```

Requires `python3`, `numpy`, `curl`. No pandas, scipy, sklearn or R. Downloads the 447 MB matrix,
verifies SHA256, ranks, then validates.

## The validation is the point

A ranking is worthless without proof it recovers known biology. Three checks, all in
`ws9_validation.py`:

| Check | Result |
|---|---|
| **1. Filter separation** | PASS — removed genes mean effect −1.485 / 93.2% dependent; retained +0.082 / 3.7% |
| **2. Published dependency recovery** | PASS — **29 of 31** literature-cited lineage dependencies appear in the top 60 |
| **3. Null calibration** | PASS — observed top-60 min score 2.089 clears the shuffled-null max of 1.581 |

Recovered blind, each with a cited paper:

- **HNF1B** — ccRCC lineage dependency (Patel et al., *Cancer Discovery* 2022). Rank 26, effect −1.378, the largest in the top 40.
- **RFK** — riboflavin kinase, hematological/AML dependency (*Blood* 2024, 144 Suppl 1:626). Rank 40, highest prevalence in the top 40 at 19.3% of lines.
- **KLF5** — squamous and GI epithelial cancers, ~22.5% of lines (*Cancer Research* 2021). Rank 2.
- **CBFB** — core-binding-factor AML, CBFB-MYH11 inv(16). Rank 4.

## Top of the ranking

| Rank | Gene | Frac. essential | Effect in responsive | Separation (SD) |
|---|---|---|---|---|
| 1 | NMNAT1 | 0.159 | −1.046 | 3.11 |
| 2 | KLF5 | 0.154 | −1.014 | 2.95 |
| 3 | ELMO2 | 0.150 | −0.833 | 3.43 |
| 4 | CBFB | 0.125 | −1.073 | 3.14 |
| 5 | ATP1B3 | 0.162 | −0.937 | 3.01 |
| 26 | HNF1B | 0.089 | −1.378 | 3.15 |
| 40 | RFK | 0.193 | −0.761 | 3.43 |

## Candidates worth follow-up

31 of the top 60 are not in the curated known list. **C3orf38** is the most interesting: an
uncharacterized open-reading-frame protein (DUF4518, NTF2-like domain) ranking in the top 31 of
18,530 genes for selective essentiality, with no published cancer dependency study found. That is
a hypothesis, not a finding.

## What this does not claim

- **Not a drug and not a therapy.** This is a target-discovery filter.
- **No lineage-specific claim.** `Model.csv` is behind the DepMap portal Cloudflare gate, which
  this session could not pass, so no tissue attribution is made for any gene. Joining lineage
  annotation to these scores is the highest-value next step and is blocked only on that gate.
- **Cell lines are not tumours**: no stroma, no immune context, no normal-tissue toxicity.
- Recovering known genes validates the method, not any individual unstudied candidate.
- Not medical advice, no clinical implication.
