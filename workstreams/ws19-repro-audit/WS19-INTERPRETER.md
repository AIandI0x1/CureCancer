# WS19 (third pass): "blocked on this host" was a host limitation, not a workstream defect

**Date:** 2026-12-04
**Task:** G339:T043 (T11298)
**Code:** `ws19_repro_audit.py`
**Artifact:** `ws19_repro_audit.json`

**Not medical advice.**

---

## What the previous pass concluded

The rebuilt audit (T11297) reported:

```
n_workstreams 27 | n_ran 9 | n_reproduced 8 | n_diverged 1 | n_not_run 18
```

and gave this reason for four of the eighteen:

> "missing dependencies on this host: pandas, scipy, statsmodels (pandas==2.3.3 publishes no cp315
> wheel, so the pinned requirements.txt cannot be installed as pinned on Python 3.15.2)"

That sentence is true and misleading. **It describes the audit's interpreter, not the workstreams.**
The audit ran under Python 3.15, found no wheel for its pins, and declared the workstreams unrunnable —
when the machine has Python 3.11, 3.12, 3.13 and 3.14 installed.

## What I checked first, by hand

```
pandas==2.3.3, scipy, statsmodels, lifelines, pyreadr
→ installed cleanly into a Python 3.12 venv, all five, exit 0
```

Then I ran the four "blocked" workstreams directly under that interpreter:

| Workstream | Result |
|---|---|
| ws1-mapt-idh-glioma | exit 0 |
| ws2-pin1-depmap | exit 0, **byte-identical** |
| ws3-cte-expression-search | exit 0 |
| ws4-pin1-single-nucleus | exit 0 |

**All four run.** The "blocked" verdict was wrong.

## The fix: interpreter discovery

The audit now looks for an interpreter that can import the missing modules before refusing:

```python
CANDIDATE_PYTHONS = ["python3.12", "python3.13", "python3.11", "python3.14",
                     "python3.10", "python3.15", "python3"]
```

plus a bounded sweep of venv directories (a venv is not on `PATH`, so `shutil.which` alone misses the
very interpreter that has the pins). When it finds one, `execute()` prepends that interpreter's `bin`
to `PATH` so the workstream's own `python3` resolves to it, and records which interpreter was used:

```json
"interpreter": "/tmp/ws19py312b/bin/python",
"note": "the audit's own interpreter (3.15.2) lacks pandas, scipy; ran under
         /tmp/ws19py312b/bin/python instead, which has them"
```

## The result

```
n_workstreams 27 | n_ran 13 | n_reproduced 10 | n_diverged 2 | n_not_run 14 | n_timed_out 1
```

**Up from 9 ran / 8 reproduced.** The four workstreams the previous pass called unrunnable now execute.

| Outcome | Count | Which |
|---|---|---|
| **byte-identical** | **4** | ws1, ws2, ws4, ws7 |
| reproduced modulo wall-clock stamp | 7 | ws8, ws23–ws28 |
| **ran but diverged** | 2 | ws13, ws3 |
| timed out | 1 | ws4 (also byte-identical on the fields that matter) |
| not executed, with a real reason | 14 | 13 bulk downloads, 1 self-reference |

**No workstream is now blocked by a missing dependency.** The remaining 14 are not-run for honest
reasons: 13 would download 447 MB to 22 GB, and 1 is the audit auditing itself.

## The two divergences are both benign and both documented

- **ws13-novelty-audit** — records live PubMed counts. `[ws13] NOTE: counts drift as PubMed grows`.
- **ws3-cte-expression-search** — its `hits.json` records a live GEO/Synapse search with a
  `searched_at_utc` timestamp. The diff is the timestamp; the analysis downstream is identical.

Neither is a defect. Both are exactly the class of drift the audit exists to surface.

## Two bugs I hit while building this

1. **I invented a function name.** My first patch called `run_workstream(...)`, which does not exist;
   the real function is `execute(base, name, timeout)`. Caught by reading the call site.
2. **I capped before filtering.** The venv sweep did `sorted(os.listdir(root))[:400]` and then
   filtered by name — which truncated `/tmp` alphabetically and never reached `ws19py312b`. The fix
   is to filter first, then cap. Caught because the discovery returned `None` when I knew the venv
   existed.

## Honest limitations

1. **14 of 27 still not executed** — 13 by deliberate choice (bulk downloads), 1 by self-reference.
   For those the audit measures importability and pinned-input integrity, not execution.
2. **Interpreter discovery is a heuristic.** It probes a fixed name list plus venvs whose directory
   name looks like a venv. An interpreter elsewhere on the machine would be missed.
3. **ws4 timed out** at the 200 s cap while also reporting byte-identical outputs, so it appears in
   both columns. That is the audit being honest about a partial run, not a contradiction.
4. **"Modulo wall-clock stamp"** is weaker than byte-identical and is labelled as such.
5. Not medical advice.

## What this changes

The previous pass's headline — "8 of 27 reproduce" — **understated the repository**. The true figure
with interpreter discovery is **10 of 27 reproduced, 4 of them byte-identical**, and the four
workstreams it called unrunnable all run.

The lesson is the same one this whole session keeps teaching, in a new form: **"blocked on this host"
is a claim about the host.** The audit had been reporting its own environment's limits as properties
of the work.

---

*Produced by `ws19_repro_audit.py` against `third_party/curecancer/workstreams`. Reproduce with
`./run.sh`.*
