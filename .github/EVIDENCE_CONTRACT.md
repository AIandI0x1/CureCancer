# The CureCancer Evidence Contract

This file is the rule every workstream follows. It exists because the repo's second principle —
**"Reproducible or it didn't happen"** — is only enforceable if a reviewer can check four specific
things without asking the author anything.

> **Prose describing work is not work.** A README paragraph that says "we analysed GSE319253 and
> found PIN1 lower" is a claim. A README paragraph that names the accession, the script, the
> command and the run log is evidence. Only the second kind lands on `main`.

Not medical advice. No patient-level data. No PII.

---

## 1. The four mandatory fields

Every PR that changes a result, a number, a figure, a table, or a claim must supply all four. A PR
missing any one of them is closed, not reviewed.

| # | Field | What satisfies it | What does not |
|---|---|---|---|
| 1 | **Dataset accession** | A resolvable identifier: GEO `GSE####`, dbGaP `phs######`, TCGA study id, DepMap release tag, ICGC/ARGO, SEER submission, EGA. Plus the access model (open / approval-gated). | "public data", "TCGA data", a bare portal URL with no study id |
| 2 | **Code path** | The repo-relative path of the script or notebook that produces the number, e.g. `workstreams/ws2-pin1-depmap/analyze.py`. | "the analysis script", a gist, an uncommitted local file |
| 3 | **Reproducing command** | One copy-pasteable command from a clean clone, e.g. `./workstreams/ws2-pin1-depmap/run.sh`. | "run the pipeline", a multi-step prose recipe |
| 4 | **Run log location** | The committed path of the log the command wrote, e.g. `workstreams/ws2-pin1-depmap/results/run.log`. | "logs are available on request", a log that is git-ignored |

### 1.1 Why these four and not more

Each field closes one specific way a result becomes unverifiable:

- **Accession** closes *"which data?"* — without it, a reader cannot tell whether the number came
  from the cohort the README describes or from a different release of it.
- **Code path** closes *"which code?"* — a number with no committed producer is a transcription,
  and transcriptions drift.
- **Reproducing command** closes *"how?"* — if re-running takes a paragraph of instructions, nobody
  re-runs it, and an unre-run result is an unverified result.
- **Run log location** closes *"did it actually run?"* — the log is the only artifact that
  distinguishes a computed number from a typed one.

## 2. The traceability rule

**Every number in prose must be present in a committed machine-readable results file.**

- Prose (README, PR body, issue comment) may round, format, or summarise. It may not introduce.
- The results file is the source of truth: `results/results.json`, `results/h2_results.json`,
  `results/pin1_by_lineage.csv` — whatever the workstream commits.
- If a number appears in a README table and nowhere in the results file, that is a defect, and it is
  reportable with the *Bug report* template under "Number not traceable".

A reviewer checks this by picking two numbers from the prose at random and grepping the results file
for them. Two misses = request changes.

## 3. The pinning rule

Every input that is not committed must be pinned by content hash.

- `SHA256SUMS.pinned` at the workstream root, in `sha256sum -c` format, covering every downloaded
  input the analysis reads.
- `run.sh` verifies the checksums **before** it analyses, and fails closed (`set -euo pipefail`).
- Dependencies are pinned to exact versions in `requirements.txt` (or a lockfile / container digest).
  Ranges (`numpy>=1.2`) are not pins.
- Data that cannot be committed (patient-level, large, licence-restricted) is rebuilt by a `fetch`
  step from the pinned accession, and its hash is still pinned.

## 4. The honesty rule

Every workstream README ends with a **"What this does NOT show"** section. It must name, at minimum:

1. the confounders the analysis did not adjust for;
2. the direction the residual bias would push the estimate;
3. what result would falsify the finding.

An empty or missing section is a review blocker. "Nothing — the result is robust" is not an
acceptable answer; it means the author has not looked.

## 5. Analytic changes must be disclosed

If a threshold, filter, or model changes **after** group results have been seen, the change is
disclosed in the README with the reason and the before/after sample counts, and the pre-change
version is retained in the results file as a sensitivity analysis.

Precedent: WS4 lowered the GSE155114 QC cut from 1000 UMI / 400 genes to 500 / 300 after the first
pass kept only 10,643 nuclei; the strict version is retained as `..._strictQC_sensitivity` and both
give the same conclusion. That is the standard.

## 6. What may never be committed

- Patient-level rows, even de-identified and even from open tiers. Rebuild from the API instead.
- PII of any kind.
- Medical advice, or any statement a patient could act on clinically.
- A result produced by a run that did not happen. If a dataset cannot be obtained, the workstream
  records the **measured blocker** — URL, HTTP status, date — and reports no result.

Precedent: WS2 could not fetch DepMap 26Q3 (portal behind human verification, figshare API HTTP 403)
and said so in its README rather than substituting a number from an unrun pipeline.

## 7. Review gate

A maintainer merges only when all of the following hold:

| Check | Question | Fail action |
|---|---|---|
| Reproducibility | Does the reproducing command run from a clean clone? | request changes |
| Evidence | Are all four mandatory fields present and resolvable? | close |
| Traceability | Do two sampled prose numbers appear in the results file? | request changes |
| Honesty | Is "What this does NOT show" present, specific, and non-empty? | request changes |
| Scope | Is this one reviewable unit? | request split |

Two approvals for anything touching methods; one for docs.

## 8. Applying the contract to an existing workstream

The contract binds new work immediately. For workstreams merged before it existed, the gap is
recorded rather than assumed away — see `ROADMAP.md` Phase 2 for the current conformance state.
