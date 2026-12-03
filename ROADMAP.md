# CureCancer Roadmap

The single terminal criterion: **cancer is actually cured** — curative therapy exists and is deployed, confirmed by peer-reviewed clinical evidence and a public verdict. Everything below is scaffolding toward that.

## Phase 1 — Public repo bootstrap ✅

- Repo `AIandI0x1/CureCancer` created, public, default branch `main`.
- Evidence: creation metadata recorded by the bootstrapping system.

## Phase 2 — Mission docs + structure ✅

- [x] README (mission, principles, how to contribute)
- [x] ROADMAP (this file)
- [x] CONTRIBUTING (contribution workflow)
- [x] LICENSE (MIT)
- [x] .gitignore (data/science/python hygiene)
- [x] Issue templates — `.github/ISSUE_TEMPLATE/workstream-proposal.yml` and `.github/ISSUE_TEMPLATE/bug-report.yml`
- [x] Pull request template — `.github/PULL_REQUEST_TEMPLATE.md`
- [x] Evidence contract — `.github/EVIDENCE_CONTRACT.md`

Phase 2 is complete as of the commit that landed the templates and the contract. The evidence
contract is the operative rule for all new work; § "Contract conformance of merged work" below
records, honestly, where the workstreams merged before it fall short.

## Phase 3 — Research landscape survey ✅

`LANDSCAPE.md` ranks open datasets (GDC/TCGA, cBioPortal, DepMap, ICGC ARGO, SEER) and open tooling
(Bioconductor, nf-core/sarek + oncoanalyser, Galaxy) by openness × reproducibility × access cost,
and names three candidate first workstreams. Every link was verified live during the survey and each
entry states its access model, including where approval gates exist.

## Phase 4 — First reproducible workstream ✅

WS1 (`workstreams/ws1-mapt-idh-glioma/`) is the top-ranked candidate from `LANDSCAPE.md` — the
one-command TCGA reproducer — shipped as a minimal reproducible pipeline:

| Requirement | How WS1 satisfies it |
|---|---|
| Pinned data snapshot | `SHA256SUMS.pinned` pins the derived table (`0d1abda6…063a`); `run.sh` refuses to run on a mismatch |
| Pinned dependencies | `requirements.txt` with exact versions (`lifelines==0.30.3`, `numpy==2.5.5`, `pandas==2.3.3`, `scipy==1.18.1`) |
| One-command run | `./run.sh` — fetch if missing → verify sha256 → analyse → `results/run.log` |
| Results committed with run log | `results/results.json` + `results/run.log` |

## Phase 5+ — Sustain (ongoing)

Keep the repo alive: review contributions, refresh the landscape quarterly, open new workstreams.
The goal stays open until the terminal criterion is met.

Merged workstreams: WS1 (TCGA glioma, PR #5), WS2 (DepMap PIN1 dependency, PR #6), WS3 (CTE
expression search + H2, PR #7), WS4 (CTE single-nucleus PIN1, PR #9), GOV (issue templates +
evidence contract, PR #11).

Open workstreams, all reproducible and awaiting review: WS5 age adjustment (#10), WS5 snRNA
global-shift (#12), WS9 selective dependencies (#13), WS10 lineage (#14), WS11 therapeutic window
(#15), WS12 co-dependency (#16), WS13 novelty audit (#17), WS14 co-essentiality (#18), WS15
expression test (#19), WS16 DPH pathway (#20), WS17 drug proxy (#21).

**Where this actually stands is in [`FINDINGS.md`](FINDINGS.md), not here.** The short version:
two hypotheses were tested and refuted (CTE PIN1 is an age effect; the C3orf38 integrin hypothesis
fails on expression data), and one lead survived every filter (DPH6, haematopoietic-enriched at
2.37×, p=5.6e-09, in the diphthamide pathway) with its mechanism still unvalidated.

The terminal criterion is unchanged and unmet. No phase below moves it.

---

## Contract conformance of merged work

Measured against `.github/EVIDENCE_CONTRACT.md` § 1 (the four mandatory fields) on the commit that
landed this file. This is a record of the gap, not a claim that it is closed.

| Workstream | Accession | Code path | Reproducing command | Run log | Honesty § | Pinned |
|---|---|---|---|---|---|---|
| ws1-mapt-idh-glioma | ✅ `lgg/gbm_tcga_pan_can_atlas_2018` | ✅ `fetch.py` | ✅ `./run.sh` | ✅ `results/run.log` | ✅ | ✅ |
| ws2-pin1-depmap | ✅ DepMap 22Q2, EH7554/EH7558 | ❌ `analyze.py` not named in README | ✅ `./run.sh` | ✅ `results/run.log` | ✅ | ✅ |
| ws3-cte-expression-search | ✅ GSE319253, GSE155114, GSE261807 | ✅ `search.py`, `test_h2.py`, `genesets.py` | ❌ no reproduce section; `run.sh` not named | ❌ `results/run.log` exists but is not named | ✅ | ✅ |
| ws4-pin1-single-nucleus | ✅ GSE261807, GSE155114 | ✅ `analyze.py`, `genes.py` | ✅ `./run.sh` | ✅ `results/run.log` | ✅ | ✅ |

Two gaps remain and are open work, not waived: WS2 does not name the script that produces its
numbers, and WS3 has neither a reproduce section nor a named run log. Both are one-line README
fixes and should land as a small follow-up PR rather than being quietly declared conformant.

## Non-goals

- Medical advice. Nothing here tells any patient what to do — research infrastructure only.
- Proprietary data hosting. Open data or pointers; never leaked PII.
- Claiming progress that isn't evidenced. See Principles in README.
