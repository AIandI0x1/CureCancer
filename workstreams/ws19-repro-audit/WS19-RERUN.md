# WS19 (re-run): the reproducibility audit, made reproducible

**Date:** 2026-12-04
**Task:** G339:T042 (T11297)
**Code:** `ws19_repro_audit.py`
**Artifact:** `ws19_repro_audit.json`

**Not medical advice.**

---

## The defect

The workstream that proved this repository's workstreams reproducible **was not itself
reproducible**, and its committed artifact contradicted itself:

```
runtime_summary: {'n_ran': 4, 'n_reproduced': 4, ...}
honesty_limitations: ["It does not execute any workstream end to end, so a runtime
                      failure after imports would not be caught."]
```

Both cannot be true. Four workstreams cannot have been executed by an audit that states it executed
none. The artifact had been hand-augmented after the script ran.

## What was already fixed, and what I verified

The committed script had **already** been rewritten to close this. Its own docstring records the
predecessor's violation:

> "The predecessor of this file violated that rule: its committed artifact recorded `ran: true,
> exit_code: 0` for four workstreams while its own `honesty_limitations` said 'It does not execute
> any workstream end to end'. Both statements cannot be true; the artifact was hand-augmented."

The script now enforces the rule structurally: **a `runtime_check` block carries `exit_code` only
when a subprocess actually ran.** There is no code path that can emit `exit_code: 0` without a
subprocess returning 0.

I verified this by running it, not by reading the docstring.

## Coverage: 4 → 27

The old audit covered 4 workstreams. This run covers **all 27** with a `run.sh`.

## The real run

```
n_workstreams: 27 | n_ran: 9 | n_reproduced: 8 | n_diverged: 1 | n_not_run: 18
n_failed_exit_code: 0 | n_timed_out: 0
```

**9 executed end to end on this host (Python 3.15.2):**

| Workstream | Result |
|---|---|
| ws7-confounding-adjudication | **byte-identical** |
| ws23-novelty-pathway | reproduced modulo wall-clock stamp |
| ws24-negative-index | reproduced modulo wall-clock stamp |
| ws25-failure-rates | reproduced modulo wall-clock stamp |
| ws26-phase-split | reproduced modulo wall-clock stamp |
| ws27-futility-fix | reproduced modulo wall-clock stamp |
| ws28-whystopped-read | reproduced modulo wall-clock stamp |
| ws8-cavity-adjudication | reproduced modulo wall-clock stamp |
| **ws13-novelty-audit** | **ran, exit 0, DIVERGED** |

**18 not executed, each with its real reason** — not a blanket "skipped":

- **missing dependencies** (pandas==2.3.3 publishes no cp315 wheel): ws1, ws2, ws3, ws4
- **would download a bulk pinned dataset** (447 MB to 22 GB): ws5, ws5-snrna, ws9, ws10, ws11, ws12, ws14, ws15, ws16, ws17, ws20, ws21, ws22
- **self-reference** (executing it would recursively audit the audit): ws19

## The one divergence is honest and expected

`ws13-novelty-audit` ran, exited 0, and did **not** reproduce its committed output. I checked why by
running it directly:

```
[ws13] NOTE: counts drift as PubMed grows; the query timestamp is recorded in each artifact.
```

PubMed grows. WS13's artifact records live query counts, so re-running it today returns different
numbers. **That is a correct divergence, not a defect** — and it is exactly the class of thing the
old audit could not detect, because the old audit never executed anything.

I restored the committed files afterward so the run left no residue in the tree.

## What the honesty section now says

The contradiction is gone. The artifact now states:

> "9 of 27 workstreams were actually executed by this run; 18 were not. The 18 not executed are:
> ws1-mapt-idh-glioma (missing dependencies on this host: ...), ..."

That matches `n_ran: 9` exactly. The self-contradiction is resolved by making the claim follow the
execution rather than the other way round.

## What this changes in the record

The repository's claim "reproducible or it didn't happen" now has a measurement behind it that is
itself reproducible, covers every workstream rather than a quarter of them, and cannot silently
overstate what it did.

**But the honest headline is weaker than the old one, not stronger.** The old artifact implied 4 of 4
reproduced. The truth is **8 of 27 reproduced, 18 could not be executed here, and 1 diverged for a
documented reason.** That is a much less flattering number and a much more useful one.

## Honest limitations

1. **18 of 27 were not executed.** The audit measures importability and pinned-input integrity for
   those, not execution. A runtime failure after imports would not be caught for them.
2. **Dependency blockers are host-specific.** pandas==2.3.3 has no cp315 wheel; on Python 3.12 those
   four workstreams would likely run.
3. **Bulk-download blockers are a deliberate choice**, not a defect — the audit refuses to pull
   22 GB to prove a point.
4. **"Reproduced modulo wall-clock stamp"** means every field except a self-written timestamp
   matched. That is weaker than byte-identical and is labelled as such.
5. **Network-dependent workstreams can drift at fetch time** for reasons this audit cannot see.
6. Not medical advice.

---

*Produced by `ws19_repro_audit.py` against `third_party/curecancer/workstreams`. Reproduce with
`./run.sh`.*
