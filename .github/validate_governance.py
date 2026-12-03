#!/usr/bin/env python3
"""Validate the CureCancer governance files against the repo's own evidence contract.

Checks, all measured from the files on disk (no assertions about intent):

  A. Issue forms parse as YAML and conform to GitHub's issue-form schema:
     every body element has a known type; every non-markdown element has a unique id;
     input/textarea/dropdown carry validations.required; dropdowns and checkboxes
     have non-empty options; every field except the declared-optional ones is required.
  B. The PR template contains all four mandatory evidence fields from
     .github/EVIDENCE_CONTRACT.md section 1.
  C. The evidence contract itself defines those four fields and the honesty rule.
  D. Every repo-relative path referenced in backticks from the governance docs resolves.

Exit 0 = all checks pass. Exit 1 = at least one check failed.
"""
import os
import re
import sys

try:
    import yaml
except ImportError:
    sys.exit("PyYAML required: pip install pyyaml")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)

# Fields that are deliberately optional. Everything else must be required.
OPTIONAL_FIELDS = {"extra"}

# The four mandatory evidence fields, as they must appear in the PR template.
MANDATORY = [
    ("dataset accession", r"dataset accession"),
    ("code path", r"code path"),
    ("reproducing command", r"reproducing command"),
    ("run log location", r"run log location"),
]

failures = []
checks = 0


def check(ok, label, detail=""):
    global checks
    checks += 1
    if ok:
        print(f"  PASS  {label}")
    else:
        print(f"  FAIL  {label}" + (f" — {detail}" if detail else ""))
        failures.append(label)


print("A. Issue forms — YAML + GitHub issue-form schema")
tpl_dir = ".github/ISSUE_TEMPLATE"
forms = sorted(f for f in os.listdir(tpl_dir) if f.endswith((".yml", ".yaml")))
check(len(forms) >= 2, "at least two issue forms present", f"found {len(forms)}")

KNOWN_TYPES = {"markdown", "input", "textarea", "dropdown", "checkboxes"}
for f in forms:
    path = os.path.join(tpl_dir, f)
    try:
        doc = yaml.safe_load(open(path, encoding="utf-8"))
    except yaml.YAMLError as exc:
        check(False, f"{f} parses as YAML", str(exc))
        continue
    check(True, f"{f} parses as YAML")
    check(isinstance(doc, dict) and {"name", "description", "body"} <= set(doc),
          f"{f} has name/description/body", f"keys={sorted(doc) if isinstance(doc, dict) else type(doc)}")
    if not isinstance(doc, dict) or "body" not in doc:
        continue

    ids, bad_type, missing_val, not_required, empty_opts = [], [], [], [], []
    for el in doc["body"]:
        t = el.get("type")
        if t not in KNOWN_TYPES:
            bad_type.append(t)
            continue
        if t == "markdown":
            continue
        fid = el.get("id")
        ids.append(fid)
        if t in {"input", "textarea", "dropdown"}:
            if "validations" not in el:
                missing_val.append(fid)
            elif el["validations"].get("required") is not True and fid not in OPTIONAL_FIELDS:
                not_required.append(fid)
        if t in {"dropdown", "checkboxes"}:
            opts = el.get("attributes", {}).get("options")
            if not opts:
                empty_opts.append(fid)
            elif t == "checkboxes" and not all("label" in o for o in opts):
                empty_opts.append(fid)

    check(not bad_type, f"{f} all element types known", f"bad={bad_type}")
    check(len(ids) == len(set(ids)), f"{f} field ids unique", f"ids={ids}")
    check(not missing_val, f"{f} all input fields carry validations", f"missing={missing_val}")
    check(not not_required, f"{f} all non-optional fields required", f"not_required={not_required}")
    check(not empty_opts, f"{f} dropdown/checkbox options non-empty", f"bad={empty_opts}")

print("\nB. Pull request template — four mandatory evidence fields")
pr = open(".github/PULL_REQUEST_TEMPLATE.md", encoding="utf-8").read().lower()
for label, pattern in MANDATORY:
    check(bool(re.search(pattern, pr)), f"PR template requires {label}")
check("does not show" in pr, "PR template requires a 'What this does NOT show' section")
check("sha256sums.pinned" in pr, "PR template requires pinned inputs")

print("\nC. Evidence contract — defines the rules")
contract = open(".github/EVIDENCE_CONTRACT.md", encoding="utf-8").read().lower()
for label, pattern in MANDATORY:
    check(bool(re.search(pattern, contract)), f"contract defines {label}")
check("traceability" in contract, "contract defines the traceability rule")
check("sha256sums.pinned" in contract, "contract defines the pinning rule")
check("analytic changes must be disclosed" in contract, "contract defines disclosure of analytic changes")
check("what may never be committed" in contract, "contract defines prohibited content")
check("review gate" in contract, "contract defines the review gate")

print("\nD. Referenced paths resolve")
REF = re.compile(r"`(\.github/[A-Za-z0-9_./-]+|[A-Z][A-Za-z0-9_]*\.md)`")
refs = set()
for doc in [".github/EVIDENCE_CONTRACT.md", ".github/PULL_REQUEST_TEMPLATE.md",
            "README.md", "ROADMAP.md", "CONTRIBUTING.md"]:
    if os.path.exists(doc):
        refs.update(REF.findall(open(doc, encoding="utf-8").read()))
for f in forms:
    refs.update(REF.findall(open(os.path.join(tpl_dir, f), encoding="utf-8").read()))
for ref in sorted(refs):
    check(os.path.exists(ref), f"reference resolves: {ref}")

print(f"\n{checks - len(failures)}/{checks} checks passed")
if failures:
    print("FAILED: " + "; ".join(failures))
    sys.exit(1)
print("ALL CHECKS PASSED")
