## What this PR does

<!-- One paragraph. What question does it answer, and what is the answer? -->

## Evidence (all four required — see `.github/EVIDENCE_CONTRACT.md`)

A PR missing any of these four is closed, not reviewed.

| Field | Value |
|---|---|
| **Dataset accession** | <!-- e.g. GSE319253 (open, GEO) / phs000178 (dbGaP, approval-gated, pointer only) --> |
| **Code path** | <!-- repo-relative, e.g. workstreams/ws2-pin1-depmap/analyze.py --> |
| **Reproducing command** | <!-- one copy-pasteable command from a clean clone --> |
| **Run log location** | <!-- committed path, e.g. workstreams/ws2-pin1-depmap/results/run.log --> |

### Pinned inputs

- [ ] `SHA256SUMS.pinned` covers every downloaded input the analysis reads
- [ ] `run.sh` verifies the checksums before analysing and fails closed (`set -euo pipefail`)
- [ ] Dependencies pinned to exact versions in `requirements.txt` / lockfile / container digest

## Traceability

- [ ] Every number in this PR's prose is present in a committed machine-readable results file
- [ ] The results file path is: <!-- e.g. workstreams/ws2-pin1-depmap/results/results.json -->

## Honesty

**What this does NOT show** (required — name confounders, the direction residual bias would push,
and what would falsify the finding):

<!--
- Confounders not adjusted for: ...
- Direction of residual bias: ...
- Would falsify the finding: ...
-->

- [ ] Analytic changes made after seeing group results are disclosed, with before/after sample counts
      and the pre-change version retained as a sensitivity analysis
- [ ] If a dataset could not be obtained, the measured blocker (URL, HTTP status, date) is recorded
      and no result is reported from an unrun analysis

## Scope

- [ ] This is one reviewable unit (one question, one PR)
- [ ] Rebased onto `main`

## Safety

- [ ] No patient-level data, no PII, no medical advice
- [ ] No paywalled-only source without an open alternative noted
- [ ] Primary sources cited by DOI or PMID, not headline
