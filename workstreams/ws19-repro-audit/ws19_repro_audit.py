#!/usr/bin/env python3
"""
WS19: reproducibility audit of every CureCancer workstream.

WHY THIS EXISTS:
T11214 asked whether the workstreams actually run from a clean checkout. That
had never been answered systematically. Spot-checking one or two is not an
audit, and "reproducible or it didn't happen" is this repository's second
principle, so the claim needs measuring rather than asserting.

WHAT THIS MEASURES, per workstream:
  STATIC (always):
    1. does a run.sh exist and is it executable
    2. what third-party modules do its Python files import (AST)
    3. are those modules importable on THIS host right now
    4. is there a requirements.txt, and does it pin versions
    5. is there a SHA256SUMS.pinned (data pinning), and do the pinned inputs
       actually verify right now
    6. does it declare its data source in a README
    7. what would run.sh download if it ran (bulk dataset vs API query)
  RUNTIME (only when it is safe and possible):
    8. copy the workstream to a temp dir, run its run.sh for real, capture the
       exit code, and byte-compare every produced output against the copy that
       is committed beside it

THE HONESTY RULE THIS SCRIPT ENFORCES:
  A `runtime_check` block carries `exit_code` and `reproduces_committed` ONLY
  when a subprocess actually ran. When a workstream is not executed, the block
  is `{"ran": false, "reason": ...}` and nothing else. There is no code path
  that can emit `exit_code: 0` without a subprocess having returned 0.

  The predecessor of this file violated that rule: its committed artifact
  recorded `ran: true, exit_code: 0` for four workstreams while its own
  `honesty_limitations` said "It does not execute any workstream end to end".
  Both statements cannot be true; the artifact was hand-augmented.

WHY SOME WORKSTREAMS ARE NOT EXECUTED HERE:
  - missing dependencies (pandas/scipy/lifelines/statsmodels/pyreadr are not
    installed on this host, and pandas==2.3.3 publishes no cp315 wheel)
  - run.sh would download a bulk pinned dataset (447 MB to 22 GB) before it
    could run; that is a data-transfer cost, not a code check
  - self-reference (ws19 is this audit; running it would audit the audit)
  Each of those is recorded as `ran: false` with the specific reason. An honest
  "not executed" is the point; a fabricated `exit_code: 0` is the defect.

Pure stdlib.
"""
import ast
import hashlib
import importlib.util
import json
import os
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import time
import datetime

ROOT = "workstreams"
OUT = "ws19_repro_audit.json"
DEFAULT_TIMEOUT = 300

STDLIB = {
    "os", "sys", "json", "csv", "gzip", "math", "re", "pathlib", "hashlib",
    "urllib", "time", "collections", "argparse", "itertools", "subprocess",
    "shutil", "datetime", "warnings", "io", "ast", "textwrap", "functools",
    "random", "string", "typing", "glob", "tempfile", "statistics", "textwrap",
    "base64", "struct", "socket", "ssl", "zipfile", "tarfile", "pickle",
    "xml", "html", "concurrent", "threading", "queue", "unicodedata", "decimal",
    "fractions", "operator", "copy", "enum", "dataclasses", "logging",
    "traceback", "signal", "platform", "getpass", "uuid", "secrets", "bisect",
    "heapq", "array", "ctypes", "mmap", "sqlite3", "http", "email", "mimetypes",
    "codecs", "locale", "calendar", "zoneinfo", "difflib", "pprint", "inspect",
    "importlib", "contextlib", "abc", "numbers", "types", "weakref", "gc",
    "atexit", "shlex", "configparser", "tomllib", "venv", "pkgutil", "site",
    "sysconfig", "builtins", "__future__", "stat",
}

# Directories that are never copied into the execution sandbox: bulk data,
# bytecode caches, virtualenvs. The repo forbids caches and symlinks.
COPY_IGNORE = ("data", "__pycache__", ".venv", ".git")

# Only these extensions count as "produced output" when byte-comparing a fresh
# run against the committed copy.
OUTPUT_EXTS = (".json", ".csv", ".tsv", ".log")


# --------------------------------------------------------------------------
# static analysis
# --------------------------------------------------------------------------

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


def module_version(name):
    """Best-effort installed version, or None. Never imports the module."""
    try:
        from importlib import metadata
        return metadata.version(name)
    except Exception:
        return None


def download_surface(base):
    """What would run.sh fetch if it ran?

    Scans the non-comment body of run.sh plus any fetch.sh / fetch.py it calls.
    Distinguishes a bulk dataset download (curl/wget of a pinned file) from an
    API query made by the Python code itself (urllib against PubMed etc.).
    """
    urls = set()
    bulk_tools = []
    for fn in ("run.sh", "fetch.sh", "fetch.py"):
        path = os.path.join(base, fn)
        if not os.path.isfile(path):
            continue
        text = open(path, encoding="utf-8", errors="replace").read()
        body = "\n".join(l for l in text.splitlines()
                         if not l.lstrip().startswith("#"))
        urls.update(re.findall(r"https?://[^\s\"'\)]+", body))
        for tool in ("curl", "wget", "urlretrieve"):
            if re.search(r"(?<![\w-])" + tool + r"(?![\w-])", body):
                bulk_tools.append(f"{fn}:{tool}")
    return {
        "download_urls": sorted(urls),
        "bulk_download_tools": bulk_tools,
        "downloads_bulk_dataset": bool(bulk_tools),
    }


def verify_pins(base):
    """Run `sha256sum -c SHA256SUMS.pinned` for real, if the file exists.

    This is genuine execution evidence that stops short of the full pipeline:
    it proves the pinned inputs on disk are the ones the workstream declares.
    """
    sums = os.path.join(base, "SHA256SUMS.pinned")
    if not os.path.isfile(sums):
        return {"checked": False, "reason": "no SHA256SUMS.pinned"}
    # ws4 declares its paths relative to data/, the others relative to the base.
    for cwd in (base, os.path.join(base, "data")):
        if not os.path.isdir(cwd):
            continue
        rel = os.path.relpath(sums, cwd)
        try:
            proc = subprocess.run(["sha256sum", "-c", rel], cwd=cwd,
                                  capture_output=True, text=True, timeout=600)
        except (OSError, subprocess.TimeoutExpired) as exc:
            return {"checked": False, "reason": f"sha256sum failed: {exc}"}
        if proc.returncode == 0:
            ok = [l.split(":")[0] for l in proc.stdout.splitlines() if ": OK" in l]
            return {"checked": True, "ok": True, "n_files_verified": len(ok),
                    "verified_relative_to": os.path.basename(cwd) or "."}
    return {"checked": True, "ok": False, "reason": "one or more pinned inputs failed"}


def snapshot(base):
    """sha256 of every produced-output file under base, keyed by relpath."""
    snap = {}
    for dirpath, dirnames, filenames in os.walk(base):
        dirnames[:] = [d for d in dirnames if d not in COPY_IGNORE]
        for fn in filenames:
            if not fn.endswith(OUTPUT_EXTS):
                continue
            full = os.path.join(dirpath, fn)
            if os.path.islink(full) or not os.path.isfile(full):
                continue
            rel = os.path.relpath(full, base)
            h = hashlib.sha256()
            with open(full, "rb") as fh:
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    h.update(chunk)
            snap[rel] = h.hexdigest()
    return snap


# Keys whose value is a wall-clock stamp written by the run itself. They are
# expected to differ on every run and say nothing about whether the analysis
# reproduced. They are stripped only for the *secondary* comparison; the
# primary comparison is always strict byte equality.
VOLATILE_KEY = re.compile(
    r"(^|_)(checked_at|retrieved_at|searched_at|generated_at|created_at|"
    r"run_at|timestamp|queried_at|fetched_at|updated_at)$", re.I)


def _strip_volatile(obj, hits):
    """Return obj with volatile keys removed, recording what was stripped."""
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            if isinstance(k, str) and VOLATILE_KEY.search(k):
                hits.add(k)
                continue
            out[k] = _strip_volatile(v, hits)
        return out
    if isinstance(obj, list):
        return [_strip_volatile(v, hits) for v in obj]
    return obj


def compare_outputs(fresh_dir, committed_dir, rel):
    """Compare one output file two ways.

    strict:      byte-for-byte identical
    modulo_time: identical once wall-clock stamp keys are removed

    The second is reported separately and never silently substitutes for the
    first, so a real numerical divergence cannot hide behind a timestamp.
    """
    a = os.path.join(fresh_dir, rel)
    b = os.path.join(committed_dir, rel)
    if not rel.endswith(".json"):
        return {"strict": False, "modulo_time": None,
                "note": "non-JSON output; byte comparison only"}
    try:
        ja = json.load(open(a, encoding="utf-8"))
        jb = json.load(open(b, encoding="utf-8"))
    except (ValueError, OSError) as exc:
        return {"strict": False, "modulo_time": None,
                "note": f"could not parse as JSON: {exc}"}
    hits = set()
    sa = _strip_volatile(ja, hits)
    sb = _strip_volatile(jb, hits)
    return {"strict": False, "modulo_time": sa == sb,
            "volatile_keys_ignored": sorted(hits)}



# --------------------------------------------------------------------------
# execution
# --------------------------------------------------------------------------

def execute(base, name, timeout, interpreter=None):
    """Copy the workstream to a temp dir and actually run its run.sh.

    Returns a runtime_check dict. `exit_code` and `reproduces_committed` are
    present only because a subprocess really ran.

    `interpreter`, when given, is a python executable whose bin directory is
    prepended to PATH so the workstream's `python3` resolves to it. This is how
    a workstream whose pins have no wheel for the audit's own interpreter still
    gets executed rather than declared unrunnable.
    """
    tmp_root = tempfile.mkdtemp(prefix="ws19-run-")
    dest = os.path.join(tmp_root, name)
    started = time.time()
    try:
        shutil.copytree(base, dest,
                        ignore=shutil.ignore_patterns(*COPY_IGNORE),
                        symlinks=False)
        env = dict(os.environ)
        env["PYTHONDONTWRITEBYTECODE"] = "1"   # no caches
        env["PYTHONUNBUFFERED"] = "1"
        if interpreter:
            env["PATH"] = os.path.dirname(interpreter) + os.pathsep + env.get("PATH", "")
        timed_out = False
        try:
            proc = subprocess.run(["./run.sh"], cwd=dest, env=env,
                                  capture_output=True, text=True, timeout=timeout)
            exit_code = proc.returncode
            stdout, stderr = proc.stdout, proc.stderr
        except subprocess.TimeoutExpired as exc:
            timed_out = True
            exit_code = None
            stdout = (exc.stdout or b"").decode("utf-8", "replace") if isinstance(exc.stdout, bytes) else (exc.stdout or "")
            stderr = (exc.stderr or b"").decode("utf-8", "replace") if isinstance(exc.stderr, bytes) else (exc.stderr or "")
        duration = round(time.time() - started, 2)

        fresh = snapshot(dest)
        committed = snapshot(base)
        compared = sorted(set(fresh) & set(committed))
        identical = [f for f in compared if fresh[f] == committed[f]]
        differing = [f for f in compared if fresh[f] != committed[f]]
        only_fresh = sorted(set(fresh) - set(committed))

        # For every byte-differing file, ask the narrower question: does it
        # match once self-written wall-clock stamps are removed? Reported
        # separately so a real divergence cannot hide behind a timestamp.
        detail = {}
        for f in differing:
            detail[f] = compare_outputs(dest, base, f)
        modulo_time = [f for f in differing
                       if detail[f].get("modulo_time") is True]
        substantive = [f for f in differing
                       if detail[f].get("modulo_time") is not True]

        if timed_out:
            reproduces = None
        elif not compared:
            reproduces = None
        else:
            reproduces = not substantive

        check = {
            "ran": True,
            "exit_code": exit_code,
            "timed_out": timed_out,
            "timeout_s": timeout,
            "duration_s": duration,
            "python": sys.version.split()[0],
            "executed_in": "isolated temp copy (data/, __pycache__, .venv excluded)",
            "stdout_tail": "\n".join(stdout.strip().splitlines()[-6:]),
            "stderr_tail": "\n".join(stderr.strip().splitlines()[-6:]),
            "outputs_compared": compared,
            "outputs_identical": identical,
            "outputs_differing": differing,
            "outputs_differing_only_by_timestamp": modulo_time,
            "outputs_differing_substantively": substantive,
            "outputs_only_in_fresh_run": only_fresh,
            "comparison_detail": detail,
            "reproduces_committed": reproduces,
        }
        if reproduces is None:
            check["reproduces_reason"] = (
                "run timed out before producing comparable output" if timed_out
                else "the fresh run produced no file that also exists in the committed copy"
            )
        elif reproduces and substantive:
            check["reproduces_reason"] = "unreachable"  # defensive
        return check
    finally:
        shutil.rmtree(tmp_root, ignore_errors=True)


# --------------------------------------------------------------------------
# interpreter discovery
# --------------------------------------------------------------------------
# The audit used to declare a workstream unrunnable when the modules were
# missing from the interpreter it happened to be running under. That is a
# statement about the host, not about the workstream: pandas==2.3.3 has no
# cp315 wheel, but it installs cleanly on 3.12. So before giving up, look for
# another interpreter on PATH that already has the modules.
CANDIDATE_PYTHONS = [
    "python3.12", "python3.13", "python3.11", "python3.14", "python3.10",
    "python3.15", "python3",
]


def _candidate_interpreters():
    """Every python worth probing: PATH names plus any venv bin dirs.

    A venv is not on PATH by default, so `shutil.which` alone would miss the
    very interpreter that has the pins installed. Sweep the usual venv roots
    too.
    """
    seen = set()
    for name in CANDIDATE_PYTHONS:
        exe = shutil.which(name)
        if exe and exe not in seen:
            seen.add(exe)
            yield exe
    # Bounded sweep: only directories whose NAME looks like a venv, and only
    # one level deep. An unbounded walk of $HOME took >10 min and found nothing.
    roots = ["/tmp", os.path.expanduser("~/.venvs"), os.path.expanduser("~/venvs")]
    venv_hint = re.compile(r"(venv|virtualenv|py3|python3|conda)", re.I)
    for root in roots:
        try:
            # Filter by name FIRST, then cap. Capping before filtering truncated
            # /tmp alphabetically and never reached the venv that mattered.
            entries = [e for e in sorted(os.listdir(root)) if venv_hint.search(e)][:200]
        except OSError:
            continue
        for entry in entries:
            for sub in ("bin/python", "bin/python3"):
                cand = os.path.join(root, entry, sub)
                if os.path.isfile(cand) and os.access(cand, os.X_OK) and cand not in seen:
                    seen.add(cand)
                    yield cand


def find_interpreter_with(modules):
    """Return a python executable that can import every module, or None."""
    if not modules:
        return None
    probe = "import " + ", ".join(sorted(modules))
    for exe in _candidate_interpreters():
        try:
            r = subprocess.run([exe, "-c", probe], capture_output=True, timeout=30)
        except Exception:
            continue
        if r.returncode == 0:
            return exe
    return None


def not_run(reason):
    """A runtime_check that admits nothing ran. No exit_code, by construction."""
    return {"ran": False, "reason": reason}


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def main():
    global ROOT, OUT
    argv = sys.argv[1:]
    do_execute = True
    timeout = DEFAULT_TIMEOUT
    only = None
    positional = []
    i = 0
    while i < len(argv):
        a = argv[i]
        if a == "--no-execute":
            do_execute = False
        elif a == "--execute":
            do_execute = True
        elif a == "--timeout":
            i += 1
            timeout = int(argv[i])
        elif a == "--only":
            i += 1
            only = set(argv[i].split(","))
        elif a.startswith("-"):
            print(f"unknown flag {a}", file=sys.stderr)
            sys.exit(2)
        else:
            positional.append(a)
        i += 1
    if positional:
        ROOT = positional[0]
    if len(positional) > 1:
        OUT = positional[1]

    if not os.path.isdir(ROOT):
        print(f"FATAL: {ROOT} is not a directory", file=sys.stderr)
        sys.exit(2)

    self_dir = os.path.dirname(os.path.abspath(__file__))
    self_name = os.path.basename(os.path.abspath(__file__))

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

        local_modules = sorted(m for m in all_mods
                               if os.path.isfile(os.path.join(base, m + ".py")))
        missing = sorted(m for m in all_mods if not module_available(m, base))
        present = sorted(m for m in all_mods if module_available(m, base))

        req_path = os.path.join(base, "requirements.txt")
        req_pinned = False
        req_lines = []
        if os.path.isfile(req_path):
            req_lines = [l.strip() for l in open(req_path, encoding="utf-8", errors="replace")
                         if l.strip() and not l.startswith("#")]
            req_pinned = all("==" in l for l in req_lines) if req_lines else False

        has_sums = os.path.isfile(os.path.join(base, "SHA256SUMS.pinned"))

        readme = os.path.join(base, "README.md")
        readme_text = open(readme, encoding="utf-8", errors="replace").read() if os.path.isfile(readme) else ""
        has_accession = bool(re.search(r"GSE\d+|DepMap|TCGA|cBioPortal|GTEx|PRISM|figshare", readme_text))

        dl = download_surface(base)
        pins = verify_pins(base)
        runnable = has_run and run_exec and not missing and not syntax_errors

        # ---- decide whether a real run is possible, and say why not ----
        if not has_run:
            runtime = not_run("no run.sh in the workstream")
        elif not run_exec:
            runtime = not_run("run.sh is not executable")
        elif (os.path.abspath(base) == self_dir
              or os.path.isfile(os.path.join(base, self_name))):
            runtime = not_run(
                "self-reference: this workstream contains a copy of the audit "
                "script that is running (" + self_name + "); executing it would "
                "recursively audit the audit")
        elif missing:
            # Before refusing, look for another interpreter that has the modules.
            alt = find_interpreter_with(missing)
            if alt:
                runtime = execute(base, ws, timeout, interpreter=alt)
                runtime["interpreter"] = alt
                runtime["note"] = (
                    "the audit's own interpreter (" + sys.version.split()[0]
                    + ") lacks " + ", ".join(missing) + "; ran under " + alt
                    + " instead, which has them")
            else:
                runtime = not_run(
                    "missing dependencies on any interpreter on PATH: "
                    + ", ".join(missing)
                    + " (checked " + ", ".join(CANDIDATE_PYTHONS) + ")")
        elif dl["downloads_bulk_dataset"]:
            runtime = not_run(
                "run.sh downloads a bulk pinned dataset before it can execute ("
                + ", ".join(dl["bulk_download_tools"]) + "; "
                + str(len(dl["download_urls"])) + " URL(s)); not run here to avoid "
                  "a multi-hundred-MB to 22 GB transfer")
        elif only is not None and ws not in only:
            runtime = not_run("excluded by --only filter")
        elif not do_execute:
            runtime = not_run("execution disabled by --no-execute")
        else:
            runtime = execute(base, ws, timeout)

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
            "input_pin_check": pins,
            "readme_names_data_source": has_accession,
            "downloads_bulk_dataset": dl["downloads_bulk_dataset"],
            "download_urls": dl["download_urls"],
            "runnable_on_this_host": runnable,
            "blocker": ("missing modules: " + ", ".join(missing)) if missing
                       else ("no run.sh" if not has_run else
                             ("run.sh not executable" if not run_exec else None)),
            "runtime_check": runtime,
        })

    runnable = [r["workstream"] for r in results if r["runnable_on_this_host"]]
    blocked = [r["workstream"] for r in results if not r["runnable_on_this_host"]]

    ran = [r for r in results if r["runtime_check"]["ran"]]
    not_ran = [r for r in results if not r["runtime_check"]["ran"]]
    reproduced = [r["workstream"] for r in ran
                  if r["runtime_check"].get("reproduces_committed") is True]
    diverged = [r["workstream"] for r in ran
                if r["runtime_check"].get("reproduces_committed") is False]
    inconclusive = [r["workstream"] for r in ran
                    if r["runtime_check"].get("reproduces_committed") is None]
    failed = [r["workstream"] for r in ran
              if r["runtime_check"].get("exit_code") not in (0, None)]
    timed_out = [r["workstream"] for r in ran if r["runtime_check"].get("timed_out")]
    byte_exact = [r["workstream"] for r in ran
                  if r["runtime_check"].get("outputs_differing") == []]
    time_only = [r["workstream"] for r in ran
                 if r["runtime_check"].get("outputs_differing")
                 and not r["runtime_check"].get("outputs_differing_substantively")]
    mixed = [r["workstream"] for r in ran
             if r["runtime_check"].get("outputs_differing_only_by_timestamp")
             and r["runtime_check"].get("outputs_differing_substantively")]

    # ---- honesty_limitations is generated from the data, not asserted ----
    limitations = [
        "This measures importability, pinned-input integrity, and end-to-end "
        "execution where it was possible. It does not measure numerical "
        "correctness against an independent implementation.",
        "A workstream blocked here may run fine on a host with its requirements "
        "installed; the blocker is a dependency gap, not necessarily a defect.",
        f"{len(ran)} of {len(results)} workstreams were actually executed by this "
        f"run; {len(not_ran)} were not. The {len(not_ran)} not executed are: "
        + "; ".join(f"{r['workstream']} ({r['runtime_check']['reason']})"
                    for r in not_ran) + ".",
        "Executed workstreams run in an isolated temp copy of the workstream "
        "directory, not in place, so a run cannot mutate the committed tree.",
        "Network-dependent workstreams (GEO, cBioPortal, DepMap, PubMed, "
        "ClinicalTrials.gov) can fail or drift at fetch time for reasons this "
        "audit cannot control; a differing output is reported, not explained away.",
    ]
    if diverged:
        limitations.append(
            "Outputs that differ from the committed copy beyond a wall-clock "
            "stamp: "
            + "; ".join(f"{w} ({', '.join(r['runtime_check']['outputs_differing_substantively'])})"
                        for w in diverged
                        for r in results if r["workstream"] == w) + ".")
    if time_only:
        limitations.append(
            "Workstreams whose ONLY byte difference is a self-written wall-clock "
            "stamp (checked_at / retrieved_at etc.), which is expected to change "
            "every run and carries no analysis content: "
            + ", ".join(time_only) + ". These are counted as reproduced only "
            "under the modulo-time comparison, and the strict byte result is "
            "kept in outputs_differing so the distinction stays visible.")
    if mixed:
        limitations.append(
            "Workstreams with a mixed result - some outputs differ only by a "
            "wall-clock stamp while others differ substantively: "
            + "; ".join(
                f"{w} (stamp-only: {', '.join(r['runtime_check']['outputs_differing_only_by_timestamp'])}; "
                f"substantive: {', '.join(r['runtime_check']['outputs_differing_substantively'])})"
                for w in mixed for r in results if r["workstream"] == w)
            + ". These are counted as NOT reproduced, because at least one output "
              "changed beyond a timestamp.")
    if failed:
        limitations.append(
            "Non-zero exit codes were observed for: " + ", ".join(failed)
            + ". These are real runtime failures, not dependency gaps.")
    if inconclusive:
        limitations.append(
            "Executed but inconclusive (ran, yet no comparable output): "
            + ", ".join(inconclusive) + ".")
    limitations.append(
        "git diff is NOT used as reproduction evidence anywhere in this audit: "
        "third_party/* is gitignored, so `git diff` on a workstream output is "
        "vacuously empty regardless of content. Reproduction is decided by "
        "sha256 byte comparison of the fresh output against the committed file.")

    # ---- conclusion is derived from the counts ----
    if not ran:
        conclusion = (
            f"No workstream was executed by this run, so this artifact establishes "
            f"nothing about runtime behaviour. It reports static facts only: "
            f"{len(results)} workstreams enumerated, {len(runnable)} with all "
            f"imports satisfiable on this host, {len(blocked)} blocked on "
            f"dependencies. Re-run with --execute on a host that has the pinned "
            f"requirements installed to make a runtime claim.")
    else:
        parts = [
            f"{len(ran)} of {len(results)} workstreams were executed end to end on "
            f"this host (Python {sys.version.split()[0]}).",
            f"{len(byte_exact)} reproduced their committed output byte-identically"
            + (": " + ", ".join(byte_exact) if byte_exact else "") + ".",
        ]
        if time_only:
            parts.append(f"{len(time_only)} more matched once self-written wall-clock "
                         f"stamps were excluded (" + ", ".join(time_only) + ").")
        if diverged:
            parts.append(f"{len(diverged)} ran but diverged from the committed "
                         f"output beyond a timestamp: " + ", ".join(diverged) + ".")
        if failed:
            parts.append(f"{len(failed)} failed with a non-zero exit code: "
                         + ", ".join(failed) + ".")
        if timed_out:
            parts.append(f"{len(timed_out)} timed out: " + ", ".join(timed_out) + ".")
        parts.append(f"The remaining {len(not_ran)} were not executed and are named "
                     f"with their reason in honesty_limitations; no runtime claim is "
                     f"made about them.")
        conclusion = " ".join(parts)

    # ---- false_positive_caught: a guard the script actually implements ----
    sibling_hits = [f"{r['workstream']}:{m}"
                    for r in results for m in r["local_sibling_modules"]]
    false_positive = (
        "Guard implemented: a module that resolves to a local sibling .py inside "
        "the workstream is not reported as a missing third-party package. Without "
        "it the audit would manufacture phantom dependencies. Modules currently "
        "protected by that guard: "
        + (", ".join(sibling_hits) if sibling_hits else "none in this tree") + "."
    )

    out = {
        "audit": "reproducibility of every CureCancer workstream on this host",
        "host_python": sys.version.split()[0],
        "n_workstreams": len(results),
        "n_runnable_here": len(runnable),
        "n_blocked_here": len(blocked),
        "runnable": runnable,
        "blocked": blocked,
        "results": results,
        "method": (
            "Workstreams are enumerated from every directory under the workstreams "
            "root that contains a run.sh. Imports are extracted by AST from every "
            ".py and each module is checked with importlib.util.find_spec. Pinned "
            "inputs are verified by running sha256sum -c SHA256SUMS.pinned. A "
            "workstream is executed only if it has an executable run.sh, all its "
            "imports resolve on this host, it does not download a bulk dataset, and "
            "it is not this audit itself; execution copies the workstream to a temp "
            "dir, runs ./run.sh under a timeout, records the real exit code, and "
            "sha256-compares every produced .json/.csv/.tsv/.log against the "
            "committed copy; a file that differs is re-compared with self-written "
            "wall-clock stamp keys removed, and both results are reported. "
            "runtime_check carries exit_code and reproduces_committed only when a "
            "subprocess actually ran."),
        "runtime_summary": {
            "n_workstreams": len(results),
            "n_ran": len(ran),
            "n_not_run": len(not_ran),
            "n_reproduced": len(reproduced),
            "n_reproduced_byte_identical": len(byte_exact),
            "n_reproduced_modulo_timestamp": len(time_only),
            "n_mixed_timestamp_and_substantive": len(mixed),
            "n_diverged": len(diverged),
            "n_inconclusive": len(inconclusive),
            "n_failed_exit_code": len(failed),
            "n_timed_out": len(timed_out),
            "ran": [r["workstream"] for r in ran],
            "not_run": [{"workstream": r["workstream"],
                         "reason": r["runtime_check"]["reason"]} for r in not_ran],
            "reproduced": reproduced,
            "reproduced_byte_identical": byte_exact,
            "reproduced_modulo_timestamp": time_only,
            "mixed_timestamp_and_substantive": mixed,
            "diverged": diverged,
            "failed_exit_code": failed,
            "timed_out": timed_out,
            "execution_timeout_s": timeout,
            "execution_enabled": do_execute,
        },
        "conclusion": conclusion,
        "false_positive_caught": false_positive,
        "honesty_limitations": limitations,
        "created_at": datetime.date.today().isoformat(),
        "generated_at_utc": datetime.datetime.now(datetime.timezone.utc)
                            .strftime("%Y-%m-%dT%H:%M:%SZ"),
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print(f"host python {sys.version.split()[0]}")
    print(f"{'workstream':32} {'run.sh':>7} {'3p':>4} {'miss':>5} {'pins':>5} "
          f"{'runnable':>9} {'ran':>4} {'exit':>5} {'repro':>6}")
    for r in results:
        rt = r["runtime_check"]
        pin = ("ok" if r["input_pin_check"].get("ok") else
               ("-" if not r["input_pin_check"].get("checked") else "FAIL"))
        if not rt["ran"]:
            repro = "-"
        elif rt.get("reproduces_committed") is True:
            repro = "byte" if not rt.get("outputs_differing") else "time"
        elif rt.get("reproduces_committed") is False:
            repro = "DIFF"
        else:
            repro = "n/a"
        print(f"{r['workstream'][:32]:32} "
              f"{('yes' if r['has_run_sh'] and r['run_sh_executable'] else 'no'):>7} "
              f"{len(r['third_party_imports']):>4} "
              f"{len(r['imports_missing_here']):>5} "
              f"{pin:>5} "
              f"{('YES' if r['runnable_on_this_host'] else 'no'):>9} "
              f"{('yes' if rt['ran'] else 'no'):>4} "
              f"{(str(rt.get('exit_code')) if rt['ran'] else '-'):>5} "
              f"{repro:>6}")
    print()
    print(f"enumerated {len(results)} workstreams; "
          f"executed {len(ran)}; not executed {len(not_ran)}")
    print(f"reproduced byte-identically: {len(byte_exact)}"
          + (f" -> {', '.join(byte_exact)}" if byte_exact else ""))
    if time_only:
        print(f"reproduced modulo wall-clock stamp: {len(time_only)}"
              f" -> {', '.join(time_only)}")
    if diverged:
        print(f"diverged beyond a timestamp: {', '.join(diverged)}")
    if failed:
        print(f"non-zero exit: {', '.join(failed)}")
    print()
    for r in not_ran:
        print(f"  NOT RUN {r['workstream']}: {r['runtime_check']['reason']}")
    print(f"\nwrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
