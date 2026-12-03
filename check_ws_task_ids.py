#!/usr/bin/env python3
"""
Guard: every WS*-RESULT.md header task id must match canonical state.

WHY THIS EXISTS:
Three result documents cited the wrong task id (T11254):
  - WS22-RESULT.md cited G339:T032 (T11252), which is a task in a DIFFERENT
    goal (G289, thalamus slot manager). A reader following that id lands on
    unrelated work.
  - WS19-RESULT.md cited G339:T014 (T11214), the REPRO task opened on turn one,
    not the WS19 task that actually did the work (T11248 / G339:T029).
  - WS9-RESULT.md cited no task id at all, only "G339".

A result document that points at the wrong task is worse than one that points
at nothing, because it looks verified.

This script fails if any WS*-RESULT.md header disagrees with canonical state.
Run it in CI or before any release.

Usage:
    python3 check_ws_task_ids.py [--repo-root PATH] [--state PATH]
"""
import argparse
import json
import os
import re
import sys

# WS5 legitimately cites the -EXEC task rather than the planning task, because
# the execution task is what produced the result. Allow an explicit exception
# list rather than loosening the check for everyone.
ALLOWED = {
    ("WS5-RESULT.md", "G339:T010"),
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo-root", default="third_party/curecancer")
    ap.add_argument("--state", default="0x1-proof-kernel/0x1/right/authority/state/main.json")
    args = ap.parse_args()

    with open(args.state, encoding="utf-8") as fh:
        state = json.load(fh)

    # WS number -> (task_id, task_ref) for the task whose title names that workstream
    ws2task = {}
    for tid, rec in state.get("tasks", {}).items():
        title = rec.get("title") or ""
        m = re.match(r"WS(\d+)[:\s-]", title)
        if not m:
            continue
        n = int(m.group(1))
        # prefer the plain "WSn:" task over "WSn-EXEC"
        if n not in ws2task or title.startswith(f"WS{n}:"):
            ws2task[n] = (tid, rec.get("task_ref"))

    docs = []
    for dirpath, _, files in os.walk(args.repo_root):
        for f in files:
            if re.match(r"WS\d+-RESULT\.md$", f):
                docs.append(os.path.join(dirpath, f))

    if not docs:
        print(f"FAIL: no WS*-RESULT.md found under {args.repo_root}", file=sys.stderr)
        return 2

    problems = []
    for path in sorted(docs):
        name = os.path.basename(path)
        n = int(re.match(r"WS(\d+)-", name).group(1))
        with open(path, encoding="utf-8", errors="replace") as fh:
            text = fh.read()
        m = re.search(r"G339:T(\d+)", text)
        cited = f"G339:T{m.group(1)}" if m else None

        canon = ws2task.get(n)
        if not canon:
            problems.append((name, cited, None, f"no canonical task titled WS{n}"))
            continue
        tid, ref = canon

        if cited is None:
            problems.append((name, None, ref, "header cites no task id"))
            continue
        if (name, cited) in ALLOWED:
            continue
        if cited != ref:
            problems.append((name, cited, ref, "cites the wrong task"))

    if problems:
        print(f"FAIL: {len(problems)} of {len(docs)} result docs have a bad task id",
              file=sys.stderr)
        for name, cited, ref, why in problems:
            print(f"  {name}: cites {cited}, should be {ref} ({why})", file=sys.stderr)
        return 1

    print(f"OK: all {len(docs)} WS*-RESULT.md headers match canonical state")
    return 0


if __name__ == "__main__":
    sys.exit(main())
