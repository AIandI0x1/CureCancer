# CureCancer

An open, long-running public effort to **cure cancer** — open research, open data, reproducible science, public collaboration.

> **This goal completes only when cancer is actually cured** — no proxy metric, publication count, repo activity, or model result substitutes for that verdict. Everything here is scaffolding toward that one outcome.

## Why this exists

Cancer still kills ~10 million people a year. Progress is fragmented across paywalled papers, irreproducible pipelines, and siloed datasets. This repo is a standing public surface where that fragmentation gets repaired in the open, one reproducible artifact at a time.

## Principles

1. **Open by default.** Research, data handling, and methods live here in the open. No silent progress.
2. **Reproducible or it didn't happen.** Pinned data, pinned deps, one-command runs.
3. **Evidence over claims.** Every result links its data, code, and run log. Prose describing work is not work.
4. **Patients first.** If a choice trades rigor for speed of appearance, choose rigor — the people this serves cannot afford theater.
5. **Compounding.** Each phase builds on the last. Small durable artifacts beat grand announcements.

## How to contribute

- Read `CONTRIBUTING.md` for the workflow.
- Read `.github/EVIDENCE_CONTRACT.md` for the evidence rules every PR must satisfy.
- Read `ROADMAP.md` for where we are and what's next.
- Open an issue to propose a workstream; open a PR to land one. Templates for both live in `.github/`.
- Every PR must link data + code + reproduction steps + run log.

## Layout

| Path | What |
|---|---|
| `ROADMAP.md` | Phases, current position, next workstreams |
| `CONTRIBUTING.md` | How to propose and land work |
| `.github/EVIDENCE_CONTRACT.md` | The evidence rules every PR must satisfy |
| `.github/ISSUE_TEMPLATE/` | Workstream proposal and bug report templates |
| `.github/PULL_REQUEST_TEMPLATE.md` | The PR evidence checklist |
| `LANDSCAPE.md` | Ranked open datasets, publications, reproducible pipelines |
| `LICENSE` | Terms of use (MIT) |

## Status

- [x] Phase 1: public repo bootstrap (this repo exists)
- [x] Phase 2: repo structure + mission docs — including issue templates, PR template and the evidence contract in `.github/`
- [x] Phase 3: research landscape survey — `LANDSCAPE.md`
- [x] Phase 4: first reproducible workstream — WS1, `workstreams/ws1-mapt-idh-glioma/`
- [ ] Phase 5+: sustain — review, refresh, open new workstreams (ongoing; 4 workstreams merged, 1 open)

Every PR must satisfy `.github/EVIDENCE_CONTRACT.md`: dataset accession, code path, reproducing
command, and run-log location. `ROADMAP.md` records where the workstreams merged before the contract
still fall short of it.

---

*Maintained in the open. The goal stays open until cancer is cured.*
