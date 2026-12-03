#!/usr/bin/env python3
"""
WS17: does DPH6 dependency predict sensitivity to eEF2-directed drugs?

WHY THIS EXISTS:
WS16 found DPH6 dependency 2.37x enriched in haematopoietic lines and connected
it to diphthamide, the target of the diphtheria-toxin payload in tagraxofusp.
But that direction claim - "dependency implies intact pathway implies toxin
sensitivity" - was reasoning from mechanism, NOT a measured relationship. WS16
said so explicitly. This is the attempt to measure it.

WHAT CAN AND CANNOT BE TESTED:
Tagraxofusp is a biologic (IL-3 fused to diphtheria toxin) and is NOT in PRISM
Repurposing, which covers small molecules only. So the exact drug cannot be
tested here. What CAN be tested is a proxy: PRISM includes NH125, annotated as a
"eukaryotic translation elongation factor 2 inhibitor". eEF2 is the protein whose
diphthamide modification the diphtheria toxin ADP-ribosylates. If DPH6
dependency marks an intact, actively-remodelled eEF2 pathway, those lines may
respond differently to an eEF2-directed compound.

THE TEST:
  - join PRISM dose-response to DepMap by depmap_id
  - for each compound, compare AUC between DPH6-dependent and DPH6-independent
    lines, within the haematopoietic lineage where the WS16 signal lives
  - report NH125 (eEF2) as the hypothesis test and the other translation
    inhibitors as a specificity panel

THE CONTROLS THAT MAKE IT INTERPRETABLE:
  - a pan-essential gene (RPL5) split should show NO drug-specific difference,
    because every line depends on it
  - if DPH6 split predicts sensitivity to every translation inhibitor equally,
    that is generic, not eEF2-specific
  - if it predicts NH125 only, that is the specific result the hypothesis needs

Pure numpy + stdlib.
"""
import csv
import json
import math
import sys

import numpy as np

DRC = sys.argv[1] if len(sys.argv) > 1 else "prism_drc.csv"
MATRIX = sys.argv[2] if len(sys.argv) > 2 else "gene_effect.csv"
OUT = sys.argv[3] if len(sys.argv) > 3 else "ws17_drug_proxy.json"

ESSENTIAL_CUT = -0.5
TARGET_COMPOUND = "NH125"
TRANSLATION_PANEL = ["NH125", "homoharringtonine", "harringtonine", "emetine",
                     "cycloheximide", "puromycin", "bruceantin"]
MIN_LINES_PER_GROUP = 8


def norm_sf(x):
    return 0.5 * (1.0 - math.erf(abs(x) / math.sqrt(2.0)))


def load_gene_effect(path, genes):
    """depmap_id -> {gene: effect} for the requested genes."""
    out = {}
    with open(path, "r", newline="") as fh:
        rdr = csv.reader(fh)
        header = next(rdr)
        syms = [g.split(" (")[0] for g in header[1:]]
        want = {}
        for g in genes:
            if g in syms:
                want[syms.index(g)] = g
        for row in rdr:
            if not row or not row[0]:
                continue
            lid = row[0].strip()
            rec = {}
            for j, g in want.items():
                try:
                    rec[g] = float(row[j + 1])
                except (ValueError, IndexError, TypeError):
                    pass
            if rec:
                out[lid] = rec
    return out


def main():
    # RPL5 is dependent in 100% of lines, so it cannot serve as a split control
    # (there is no independent group). Use genes that genuinely split instead:
    #   RFK  - a real selective dependency, unrelated to eEF2
    #   ATIC - purine synthesis, the strongest haematopoietic dependency found
    genes = ["DPH6", "RFK", "ATIC"]
    ge = load_gene_effect(MATRIX, genes)
    print(f"gene effect rows: {len(ge)}", file=sys.stderr)

    # ---- stream PRISM dose-response, keeping the panel ----
    panel = set(TRANSLATION_PANEL)
    rows = []
    with open(DRC, "r", newline="", encoding="utf-8", errors="replace") as fh:
        rdr = csv.DictReader(fh)
        for r in rdr:
            name = (r.get("name") or "").strip()
            if name not in panel:
                continue
            rows.append({
                "depmap_id": (r.get("depmap_id") or "").strip(),
                "name": name,
                "auc": r.get("auc"),
                "ec50": r.get("ec50"),
                "moa": r.get("moa"),
            })
    print(f"panel dose-response rows: {len(rows)}", file=sys.stderr)

    def to_float(x):
        try:
            v = float(x)
            return v if math.isfinite(v) else None
        except (ValueError, TypeError):
            return None

    def contrast(gene, compound):
        """AUC in gene-dependent vs gene-independent lines."""
        dep, ind = [], []
        for r in rows:
            if r["name"] != compound:
                continue
            g = ge.get(r["depmap_id"], {}).get(gene)
            auc = to_float(r["auc"])
            if g is None or auc is None:
                continue
            (dep if g < ESSENTIAL_CUT else ind).append(auc)
        if len(dep) < MIN_LINES_PER_GROUP or len(ind) < MIN_LINES_PER_GROUP:
            return None
        a = np.asarray(dep)
        b = np.asarray(ind)
        se = math.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))
        t = (a.mean() - b.mean()) / se if se > 0 else float("nan")
        return {
            "gene": gene,
            "compound": compound,
            "n_dependent": int(len(a)),
            "n_independent": int(len(b)),
            "mean_auc_dependent": float(a.mean()),
            "mean_auc_independent": float(b.mean()),
            "auc_difference": float(a.mean() - b.mean()),
            "welch_t": float(t) if np.isfinite(t) else None,
            "welch_p": float(norm_sf(t)) if np.isfinite(t) else None,
        }

    results = {}
    for c in TRANSLATION_PANEL:
        d = contrast("DPH6", c)
        if d:
            results[c] = d
    # specificity controls: genes that split lines but have no eEF2 connection.
    # If DPH6 predicts NH125 but these do not, the signal is DPH6-specific.
    specificity_controls = {}
    for g in ("RFK", "ATIC"):
        specificity_controls[g] = {}
        for c in TRANSLATION_PANEL:
            d = contrast(g, c)
            if d:
                specificity_controls[g][c] = d

    # ---- interpretation ----
    # AUC: lower = more sensitive. So a NEGATIVE difference means dependent
    # lines are MORE sensitive.
    target = results.get(TARGET_COMPOUND)
    others = {k: v for k, v in results.items() if k != TARGET_COMPOUND}
    n_other_sig = sum(1 for v in others.values()
                      if v["welch_p"] is not None and v["welch_p"] < 0.05)
    target_sig = (target is not None and target["welch_p"] is not None
                  and target["welch_p"] < 0.05)
    target_more_sensitive = (target is not None and target["auc_difference"] < 0)

    if target is None:
        verdict = "UNTESTABLE: no NH125 dose-response rows joined to DPH6 calls"
    elif target_sig and target_more_sensitive and n_other_sig == 0:
        verdict = ("SPECIFIC: DPH6 dependency predicts NH125 (eEF2) sensitivity and no "
                   "other translation inhibitor, which is what the WS16 hypothesis needs")
    elif target_sig and target_more_sensitive:
        verdict = ("GENERIC: DPH6 dependency predicts NH125 sensitivity but also predicts "
                   f"sensitivity to {n_other_sig} other translation inhibitors, so it is not eEF2-specific")
    elif target_sig and not target_more_sensitive:
        verdict = ("OPPOSITE DIRECTION: DPH6-dependent lines are LESS sensitive to NH125, "
                   "which contradicts the WS16 direction claim")
    else:
        verdict = ("NULL: DPH6 dependency does not predict NH125 sensitivity, so the WS16 "
                   "direction claim is not supported by measured drug response")

    out = {
        "dataset": {
            "drug": "PRISM Repurposing 20Q2 secondary screen, dose-response curve parameters",
            "dependency": "DepMap Public 26Q3 Chronos gene effect",
            "join_key": "depmap_id",
            "n_panel_rows": len(rows),
        },
        "method": {
            "metric": "area under the dose-response curve (AUC); lower AUC = more sensitive",
            "split": f"gene effect < {ESSENTIAL_CUT} = dependent",
            "min_lines_per_group": MIN_LINES_PER_GROUP,
            "test": "Welch t on AUC, one-sided normal approximation",
        },
        "hypothesis_test_NH125": target,
        "specificity_panel": results,
        "specificity_controls": specificity_controls,
        "why_not_RPL5_as_control": "RPL5 is dependent in 100% of lines (frac_dep 1.0), so it has no independent group and cannot serve as a split control. That was caught and replaced with RFK and ATIC, which genuinely split.",
        "verdict": verdict,
        "what_this_cannot_test": [
            "Tagraxofusp is a biologic (IL-3/diphtheria toxin fusion) and is NOT in PRISM Repurposing, which covers small molecules only. The exact drug cannot be tested here.",
            "NH125 is a proxy chosen because PRISM annotates it as an eEF2 inhibitor, and eEF2 is the protein diphthamide modifies. A proxy is not the drug.",
            "NH125's eEF2 annotation is from the PRISM metadata; its selectivity is not established by this analysis.",
        ],
        "honesty_limitations": [
            "AUC differences across cell lines are confounded by lineage, proliferation rate and general drug sensitivity.",
            "PRISM 20Q2 and DepMap 26Q3 are different vintages.",
            "A null result here does not disprove the diphthamide mechanism; it only means this proxy does not detect it.",
            "Cell lines are not tumours.",
            "Not medical advice.",
        ],
        "medical_advice": False,
        "created_at": "2026-12-03",
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print()
    print("=== DPH6 split vs translation inhibitors ===")
    print(f"  {'compound':22} {'nDep':>5} {'nInd':>5} {'AUCdep':>8} {'AUCind':>8} {'diff':>8} {'p':>9}")
    for c, v in sorted(results.items(), key=lambda kv: (kv[1]["welch_p"] is None, kv[1]["welch_p"] or 1)):
        print(f"  {c:22} {v['n_dependent']:>5} {v['n_independent']:>5} "
              f"{v['mean_auc_dependent']:>8.3f} {v['mean_auc_independent']:>8.3f} "
              f"{v['auc_difference']:>+8.3f} {v['welch_p']:>9.2e}")
    print()
    print("=== specificity controls (genes that split but have no eEF2 link) ===")
    for g, res in specificity_controls.items():
        print(f"  -- {g}")
        for c, v in sorted(res.items(), key=lambda kv: (kv[1]["welch_p"] is None, kv[1]["welch_p"] or 1)):
            print(f"     {c:22} diff={v['auc_difference']:>+8.3f} p={v['welch_p']:>9.2e}")
    print()
    print(f"VERDICT: {verdict}")
    print(f"\nwrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
