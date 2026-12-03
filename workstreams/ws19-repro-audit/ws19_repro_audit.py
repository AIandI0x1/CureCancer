#!/usr/bin/env python3
"""
WS19: reproducibility audit of every CureCancer workstream.

WHY THIS EXISTS:
T11214 asked whether the workstreams actually run from a clean checkout. That
had never been answered systematically. Spot-checking one or two is not an
audit, and "reproducible or it didn't happen" is this repository's second
principle, so the claim needs measuring rather than asserting.

WHAT THIS MEASURES, per workstream:
  1. does a run.sh exist and is it executable
  2. what third-party modules do its Python files import
  3. are those modules importable on THIS host right now
  4. is there a requirements.txt, and does it pin versions
  5. is there a SHA256SUMS.pinned (data pinning)
  6. does it declare its data source in a README

The point is not to grade the workstreams. It is to state, in one table, which
of them a stranger could actually run today and which would fail on import.

Pure stdlib.
"""
import ast
import importlib.util
import json
import os
import re
import stat
import sys

ROOT = sys.argv[1] if len(sys.argv) > 1 else "workstreams"
OUT = sys.argv[2] if len(sys.argv) > 2 else "ws19_repro_audit.json"

STDLIB = {
    "os", "sys", "json", "csv", "gzip", "math", "re", "pathlib", "hashlib",
    "urllib", "time", "collections", "argparse", "itertools", "subprocess",
    "shutil", "datetime", "warnings", "io", "ast", "textwrap", "functools",
    "random", "string", "typing", "glob", "tempfile", "statistics", "textwrap",
    "base64", "struct", "socket", "ssl", "zipfile", "tarfile", "pickle",
}


def imports_of(path):
    """Third-party top-level modules imported by a Python file."""
    try:
        tree = ast.parse(open(path, encoding="utf-8", errors="replace").read())
    except SyntaxError as exc:
        return None, f"syntax error: {exc}"
    mods = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                mods.add(a.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom):
            if node.module and node.level == 0:
                mods.add(node.module.split(".")[0])
    return sorted(m for m in mods if m not in STDLIB), None


def module_available(name, local_dir=None):
    """True if the module is importable OR is a local .py file in the workstream.

    Local sibling modules (e.g. `genesets.py` imported by test_h2.py) are not
    third-party dependencies and must not be reported as missing packages.
    """
    if local_dir and os.path.isfile(os.path.join(local_dir, name + ".py")):
        return True
    try:
        return importlib.util.find_spec(name) is not None
    except (ImportError, ValueError, ModuleNotFoundError):
        return False


def main():
    if not os.path.isdir(ROOT):
        print(f"FATAL: {ROOT} is not a directory", file=sys.stderr)
        sys.exit(2)

    ws_dirs = sorted(d for d in os.listdir(ROOT)
                     if os.path.isdir(os.path.join(ROOT, d)))
    results = []

    for ws in ws_dirs:
        base = os.path.join(ROOT, ws)
        run_sh = os.path.join(base, "run.sh")
        has_run = os.path.isfile(run_sh)
        run_exec = bool(os.stat(run_sh).st_mode & stat.S_IXUSR) if has_run else False

        # collect imports across all python files
        all_mods = set()
        syntax_errors = []
        py_files = []
        for fn in sorted(os.listdir(base)):
            if not fn.endswith(".py"):
                continue
            py_files.append(fn)
            mods, err = imports_of(os.path.join(base, fn))
            if err:
                syntax_errors.append({"file": fn, "error": err})
                continue
            all_mods.update(mods)

        # which are missing on this host
        local_modules = sorted(m for m in all_mods
                               if os.path.isfile(os.path.join(base, m + ".py")))
        missing = sorted(m for m in all_mods if not module_available(m, base))
        present = sorted(m for m in all_mods if module_available(m, base))

        # requirements pinning
        req_path = os.path.join(base, "requirements.txt")
        req_pinned = False
        req_lines = []
        if os.path.isfile(req_path):
            req_lines = [l.strip() for l in open(req_path, encoding="utf-8", errors="replace")
                         if l.strip() and not l.startswith("#")]
            req_pinned = all("==" in l for l in req_lines) if req_lines else False

        # data pinning
        has_sums = os.path.isfile(os.path.join(base, "SHA256SUMS.pinned"))

        # readme mentions a data source
        readme = os.path.join(base, "README.md")
        readme_text = open(readme, encoding="utf-8", errors="replace").read() if os.path.isfile(readme) else ""
        has_accession = bool(re.search(r"GSE\d+|DepMap|TCGA|cBioPortal|GTEx|PRISM|figshare", readme_text))

        runnable = has_run and run_exec and not missing and not syntax_errors

        results.append({
            "workstream": ws,
            "n_python_files": len(py_files),
            "has_run_sh": has_run,
            "run_sh_executable": run_exec,
            "third_party_imports": sorted(all_mods),
            "local_sibling_modules": local_modules,
            "imports_available_here": present,
            "imports_missing_here": missing,
            "syntax_errors": syntax_errors,
            "has_requirements": bool(req_lines),
            "requirements_pinned": req_pinned,
            "has_sha256_pins": has_sums,
            "readme_names_data_source": has_accession,
            "runnable_on_this_host": runnable,
            "blocker": ("missing modules: " + ", ".join(missing)) if missing
                       else ("no run.sh" if not has_run else
                             ("run.sh not executable" if not run_exec else None)),
        })

    runnable = [r["workstream"] for r in results if r["runnable_on_this_host"]]
    blocked = [r["workstream"] for r in results if not r["runnable_on_this_host"]]

    out = {
        "audit": "reproducibility of every CureCancer workstream on this host",
        "host_python": sys.version.split()[0],
        "n_workstreams": len(results),
        "n_runnable_here": len(runnable),
        "n_blocked_here": len(blocked),
        "runnable": runnable,
        "blocked": blocked,
        "results": results,
        "method": "imports are extracted by AST from every .py in the workstream and each module is checked with importlib.util.find_spec on this host",
        "honesty_limitations": [
            "This measures importability and script presence, not numerical correctness of the output.",
            "A workstream blocked here may run fine on a host with its requirements installed; the blocker is a dependency gap, not necessarily a defect.",
            "It does not execute any workstream end to end, so a runtime failure after imports would not be caught.",
            "Network-dependent workstreams (GEO, cBioPortal, DepMap) could still fail at fetch time for reasons this audit cannot see.",
        ],
        "created_at": "2026-12-03",
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print(f"host python {sys.version.split()[0]}")
    print(f"{'workstream':32} {'run.sh':>7} {'3p imports':>11} {'missing':>8} {'pinned':>7} {'runnable':>9}")
    for r in results:
        print(f"{r['workstream'][:32]:32} "
              f"{('yes' if r['has_run_sh'] and r['run_sh_executable'] else 'no'):>7} "
              f"{len(r['third_party_imports']):>11} "
              f"{len(r['imports_missing_here']):>8} "
              f"{('yes' if r['requirements_pinned'] else 'no'):>7} "
              f"{('YES' if r['runnable_on_this_host'] else 'no'):>9}")
    print()
    print(f"runnable here: {len(runnable)}/{len(results)}")
    for r in results:
        if r["blocker"]:
            print(f"  BLOCKED {r['workstream']}: {r['blocker']}")
    print(f"\nwrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
