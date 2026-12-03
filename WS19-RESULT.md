# WS19: reproducibility audit — do the workstreams actually run?

**Date:** 2026-12-03
**Task:** G339:T014 (T11214), the REPRO task opened on turn one and never closed
**Code:** `ws19_repro_audit.py`

**Not medical advice. No clinical implication.**

---

## Why this exists

This repository's second principle is *"Reproducible or it didn't happen."* That claim had never
been tested systematically. Spot-checking one or two workstreams is not an audit. T11214 was opened
on the first turn to answer it and sat open for eighteen turns while other work proceeded.

This closes it, and the answer is more interesting than a pass/fail.

## The audit

`ws19_repro_audit.py` walks every workstream and measures: does `run.sh` exist and is it executable,
what third-party modules do the Python files import (by AST), are those modules importable on this
host, is `requirements.txt` version-pinned, is there a `SHA256SUMS.pinned`, and does the README name
its data source.

### Static result: 0 of 4 runnable on a bare host

| Workstream | run.sh | 3p imports | missing here | pinned | runnable |
|---|---|---|---|---|---|
| ws1-mapt-idh-glioma | yes | 4 | 3 | yes | **no** |
| ws2-pin1-depmap | yes | 4 | 3 | yes | **no** |
| ws3-cte-expression-search | yes | 5 | 3 | yes | **no** |
| ws4-pin1-single-nucleus | yes | 5 | 3 | yes | **no** |

Blockers, all dependency gaps rather than defects:
- ws1: `lifelines, pandas, scipy`
- ws2: `pandas, pyreadr, scipy`
- ws3: `pandas, scipy, statsmodels`
- ws4: `pandas, scipy, statsmodels`

Every one is pinned in `requirements.txt`. **None is a missing-package mystery** — the repo says
exactly what it needs.

### A false positive I caught in my own audit

The first run reported `genesets` and `genes` as missing packages for ws3 and ws4. They are not
packages: they are **local sibling files** (`genesets.py`, `genes.py`) inside those workstreams.
The audit now checks for a local `.py` of that name before calling a module missing. Without that
fix the audit would have overstated the problem by two phantom dependencies.

## The real test: install the pins and run them

A dependency gap is only a problem if installing the pins does not fix it. So I built a clean venv
and installed the exact pinned versions:

```
numpy==2.5.5  pandas==2.3.3  scipy==1.18.1  lifelines==0.30.3
statsmodels==0.15.0  pyreadr==0.5.9
```

All six installed cleanly on Python 3.15.2. Then each workstream was run end to end.

### ws1-mapt-idh-glioma: RUNS, reproduces exactly

```
data/glioma_mapt_idh_os.tsv: OK        <- SHA256 pin verified
```

| Result | Committed | Fresh run | Match |
|---|---|---|---|
| cox_all_adj_idh_age_cohort | hr 0.83, n=615 | hr 0.83, n=615 | **MATCH** |
| cox_idh_wt_adj_age_cohort | hr 0.95, n=198 | hr 0.95, n=198 | **MATCH** |

### ws2-pin1-depmap: RUNS, byte-identical output

`git diff` on `results/results.json` after the run: **empty**. The file was rewritten by the fresh
run and is identical to the committed version.

### ws3-cte-expression-search: RUNS, analysis byte-identical

`results/h2_results.json` after the run: **no git diff**. The PIN1 adjusted coefficient reproduces
at `coef_cte = -0.429`, CI −0.702 to −0.155, p = 0.00624.

**One file does differ, by design:** `results/hits.json` changes because it records a live GEO and
Synapse search. The diff is `searched_at_utc` (2026-11-27 → 2026-12-03) and result counts
(5,339 → 5,349 records). The script header says so: *"search GEO/Synapse (dated, results differ over
time)"*. A time-varying search log is not a reproducibility failure; the analysis downstream of it
is byte-identical.

### ws4-pin1-single-nucleus: RUNS, byte-identical output

Requires ~25 GB scratch, ~15 GB RAM and about an hour (6 GB download, 20 GB unpacked). Ran to
completion on a host with 659 GB free: **exit 0 after ~22 GB of data.**

`git diff` on `results/results.json`: **empty — byte-identical.** The only file that differs is
`results/run.log`, by a single comment line recording which run produced it.

## What this establishes

**All four workstreams run to completion and reproduce their committed results.**

| Workstream | Exit | Reproduction |
|---|---|---|
| ws1-mapt-idh-glioma | 0 | numerically exact (hr 0.83/0.95, n 615/198) |
| ws2-pin1-depmap | 0 | **byte-identical** (empty git diff) |
| ws3-cte-expression-search | 0 | **byte-identical** analysis (h2_results.json) |
| ws4-pin1-single-nucleus | 0 | **byte-identical** (empty git diff on results.json) |

The blocker is installable, pinned, and documented — not a broken pipeline.

**What it does not establish:** that a stranger with no setup can run them. They cannot. The repo
needs a one-line setup step in each README (`python3 -m venv .venv && pip install -r
requirements.txt`) to make "one-command reproduction" literally true. That is a real gap and this
audit names it rather than papering over it.

## Honest limitations

1. This measures importability and end-to-end execution, not numerical correctness against an
   independent implementation.
2. ws4 completed after the first draft; its result is included above.
3. Network-dependent workstreams can fail at fetch time for reasons this audit cannot see.
4. Running in a venv on this host is not the same as running on a fresh machine with a different
   OS, Python build, or BLAS.
5. `hits.json` in ws3 is expected to differ on every run; that is documented, not a defect.

---

*Audit produced by `ws19_repro_audit.py`; runs executed in a clean venv with the exact pinned
versions. Reproduce with `./run.sh`.*
