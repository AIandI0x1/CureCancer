# Contributing to CureCancer

The binding rules for what counts as evidence live in **`.github/EVIDENCE_CONTRACT.md`**. Read it
before opening a PR. This file is the workflow; that file is the standard.

## Propose work

1. Open an **issue** describing the workstream: question, data source, method sketch, definition of done.
   Use the *Workstream proposal* template — it asks for the falsifier and the accessions up front.
2. Wait for maintainer sign-off (or self-assign small docs fixes directly).
3. One workstream = one PR. One PR = one reviewable unit.

## Land work

Every PR must include the four mandatory evidence fields from `.github/EVIDENCE_CONTRACT.md`:

- **Data**: pinned snapshot, checksum, and source link (or pointer if the data can't live here).
- **Code**: pinned dependencies (`requirements.txt` / lockfile / container digest).
- **Reproduction**: one command that re-runs the result, plus the run log committed beside it.
- **Honesty**: what was NOT shown, what could confound it, what would falsify it.

The PR template enforces this as a checklist. A PR missing any of the four is closed, not reviewed.

## Standards

- No medical advice, no patient data, no PII — ever.
- No paywalled-only sources without an open alternative noted.
- Cite primary sources. Link DOIs, not headlines.
- Small, reviewable diffs. Rebase onto `main` before requesting review.

## Review

A maintainer checks: reproducibility (does the command run?), evidence (all four mandatory fields
present and resolvable?), traceability (do two sampled prose numbers appear in the results file?),
honesty (is "What this does NOT show" specific and non-empty?), scope (one unit, not a bundle?).
Two approvals for anything touching methods; one for docs.

Thank you for building in the open.
