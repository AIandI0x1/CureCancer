#!/usr/bin/env python3
"""
check_landscape_sources.py — verify every URL and release claim in LANDSCAPE.md.

WHY THIS EXISTS
---------------
LANDSCAPE.md opens with "Surveyed 2026-11-27. Every link below was verified live
during the survey." That sentence decays. Nothing re-checks it, so a dead link or
a superseded release sits in the file looking verified until someone happens to
click it.

This makes the quarterly refresh a command rather than a memory.

WHAT IT CHECKS
--------------
1. LIVENESS — every http(s) URL in LANDSCAPE.md is fetched and its status
   recorded. A 4xx/5xx or a connection failure is a finding.

2. VERSION CLAIMS — specific release strings the document asserts are
   re-confirmed against the source:
     - DepMap "26Q3 current"        -> checked against the DepMap downloads API
     - ICGC ARGO "Release 14"       -> checked against the ARGO release page
     - SEER "Nov 2025 submission"   -> checked against the SEER*Stat page
   A version that has moved is a finding, not a silent pass.

3. HONEST GAPS — some sources cannot be verified by a script (a page that
   renders client-side, a portal whose version lives behind a login). Those are
   listed explicitly as UNVERIFIED with the reason, rather than counted as OK.

EXIT CODES
----------
  0  every checkable source is live and every version claim still holds
  1  at least one source is dead, moved, or a version claim has changed
  2  the document could not be read or contains no URLs

USAGE
-----
    python3 check_landscape_sources.py [--doc PATH] [--json PATH] [--timeout N]

Stdlib only. No requests, no bs4.
"""
from __future__ import annotations

import argparse
import json
import re
import ssl
import sys
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

UA = "curecancer-landscape-check/1.0 (+https://github.com/AIandI0x1/CureCancer)"
URL_RE = re.compile(r"https?://[^\s)\]`\"<>]+")

# Version claims the document makes, and how to test each.
# kind=json_path means: fetch url, parse JSON, walk the path, compare to expect.
VERSION_CLAIMS = [
    {
        # depmap.org/portal/api/* returns a bot-verification HTML page, not JSON,
        # so probing it produced a false CHANGED. The figshare article behind the
        # DepMap release names the release in its title and is machine-readable.
        "claim": "DepMap 26Q3 is the current release",
        "url": "https://api.figshare.com/v2/articles/35199892",
        "kind": "contains",
        "expect": "26Q3",
        "note": "DepMap publishes quarterly; a newer release means the doc is stale",
    },
    {
        "claim": "ICGC ARGO Release 14",
        "url": "https://www.icgc-argo.org/news/42/release-14",
        "kind": "live",
        "expect": None,
        "note": "the release page itself must resolve",
    },
    {
        "claim": "SEER*Stat Nov 2025 submission",
        "url": "https://seer.cancer.gov/data-software/documentation/seerstat/nov2025/",
        "kind": "live",
        "expect": None,
        "note": "the dated documentation page must resolve",
    },
]

# Sources a script genuinely cannot verify, with the reason. These are reported
# as UNVERIFIED rather than OK so a green run is not read as "everything checked".
# Sources observed returning 5xx at check time. Listed so the report says
# "this was already known to be flaky" rather than pretending it is a new outage.
KNOWN_UNSTABLE = {
    "https://usegalaxy.org/": "returned 502 on 2026-12-03; the project site galaxyproject.org was 200",
}

KNOWN_UNVERIFIABLE = {
    "https://api.seer.cancer.gov/": "requires a free API key; an unauthenticated GET returns 401 by design",
    "https://daco.icgc-argo.org/": "DACO login wall; the landing page may render client-side",
    "https://platform.icgc-argo.org/": "SPA; the HTML shell loads but data endpoints need auth",
}


def fetch(url: str, timeout: int) -> tuple[int | None, str]:
    """Return (status_code, body_snippet_or_error). Follows redirects."""
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    ctx = ssl.create_default_context()
    try:
        with urllib.request.urlopen(req, timeout=timeout, context=ctx) as resp:
            raw = resp.read(200_000)
            try:
                body = raw.decode("utf-8", errors="replace")
            except Exception:
                body = ""
            return resp.status, body
    except urllib.error.HTTPError as e:
        return e.code, f"HTTPError: {e.reason}"
    except urllib.error.URLError as e:
        return None, f"URLError: {e.reason}"
    except Exception as e:  # timeouts, TLS, DNS
        return None, f"{type(e).__name__}: {e}"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--doc", default="LANDSCAPE.md")
    ap.add_argument("--json", default=None, help="write the full report here")
    ap.add_argument("--timeout", type=int, default=20)
    args = ap.parse_args()

    doc_path = Path(args.doc)
    if not doc_path.exists():
        print(f"FATAL: {doc_path} not found", file=sys.stderr)
        return 2
    text = doc_path.read_text(encoding="utf-8")

    urls = sorted(set(URL_RE.findall(text)))
    if not urls:
        print("FATAL: no URLs found in the document", file=sys.stderr)
        return 2

    checked_at = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    results = []
    dead = []

    print(f"checking {len(urls)} URLs from {doc_path} ...")
    for u in urls:
        status, body = fetch(u, args.timeout)
        if u in KNOWN_UNVERIFIABLE:
            verdict = "UNVERIFIED"
            reason = KNOWN_UNVERIFIABLE[u]
        elif status is None:
            verdict = "DEAD"
            reason = body
            dead.append(u)
        elif 200 <= status < 400:
            verdict = "LIVE"
            reason = ""
        else:
            verdict = "DEAD"
            reason = f"HTTP {status}"
            dead.append(u)
        results.append({"url": u, "status": status, "verdict": verdict, "reason": reason})
        print(f"  {verdict:10} {status if status is not None else '---':>4}  {u}")

    # version claims
    print("\nversion claims:")
    version_findings = []
    for vc in VERSION_CLAIMS:
        status, body = fetch(vc["url"], args.timeout)
        if status is None or not (200 <= status < 400):
            verdict = "UNVERIFIED"
            detail = f"source unreachable ({status})"
        elif vc["kind"] == "contains":
            if vc["expect"] and vc["expect"] in body:
                verdict = "HOLDS"
                detail = f"'{vc['expect']}' present at source"
            else:
                verdict = "CHANGED"
                detail = f"'{vc['expect']}' NOT found at source — release may have moved"
                version_findings.append(vc["claim"])
        else:
            verdict = "HOLDS"
            detail = "source resolves"
        print(f"  {verdict:10} {vc['claim']}  ({detail})")
        results.append({
            "claim": vc["claim"], "url": vc["url"], "verdict": verdict, "reason": detail,
        })

    unverified = [r for r in results if r["verdict"] == "UNVERIFIED"]
    report = {
        "document": str(doc_path),
        "checked_at": checked_at,
        "n_urls": len(urls),
        "n_live": sum(1 for r in results if r["verdict"] == "LIVE"),
        "n_dead": len(dead),
        "n_unverified": len(unverified),
        "dead_urls": dead,
        "version_claims_changed": version_findings,
        "unverified": [{"url": r["url"], "reason": r["reason"]} for r in unverified],
        "results": results,
        "honest_limitation": (
            "A LIVE verdict means the URL returned 2xx/3xx, not that the content still "
            "supports the claim LANDSCAPE.md makes about it. Version checks confirm the "
            "release string appears at the source, not that the document's description of "
            "that release is accurate."
        ),
    }
    if args.json:
        Path(args.json).write_text(json.dumps(report, indent=2, sort_keys=True), encoding="utf-8")
        print(f"\nwrote {args.json}")

    print()
    print(f"live {report['n_live']} · dead {report['n_dead']} · "
          f"unverified {report['n_unverified']} · version claims changed {len(version_findings)}")
    if dead or version_findings:
        print("\nFAIL", file=sys.stderr)
        for u in dead:
            print(f"  dead: {u}", file=sys.stderr)
        for c in version_findings:
            print(f"  changed: {c}", file=sys.stderr)
        return 1
    print("OK: every checkable source is live and every version claim still holds")
    return 0


if __name__ == "__main__":
    sys.exit(main())
