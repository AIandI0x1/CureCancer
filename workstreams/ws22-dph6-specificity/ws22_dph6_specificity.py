#!/usr/bin/env python3
"""
WS22: is the DPH6 enrichment specific, or is it the whole diphthamide pathway?

WHY THIS EXISTS:
WS16 found DPH6 dependency 2.37x enriched in haematopoietic lines (p=5.6e-09), and
WS21 bootstrapped it as stable (95% CI 1.70-3.13, 2000/2000 resamples). But the
per-gene table also shows DPH5 at 1.59x (p=2.1e-03) and DPH2 at 1.50x (p=1.7e-02).
If the whole pathway trends up together, then "DPH6 is enriched" is really "the
diphthamide pathway is enriched" and DPH6 is just the member with the most power.

That distinction matters for what the finding means:
  - pathway-level: haematopoietic lines need diphthamide, which is consistent with
    the tagraxofusp mechanism but says nothing about DPH6 specifically
  - gene-level: DPH6 has a dependency beyond its pathway neighbours, which would be
    a genuinely DPH6-specific observation

METHOD:
  1. correlate DPH6 dependency with each other DPH member across lines. High
     correlation means they move together (one pathway signal).
  2. test whether DPH6's haematopoietic enrichment SURVIVES adjusting for the mean
     of the other pathway members. If it does, DPH6 carries signal beyond the
     pathway. If it collapses, it was the pathway.
  3. report both, and state which reading the data supports.

Pure numpy + stdlib.
"""
import csv
import gzip
import json
import math
import re
import sys

import numpy as np

MATRIX = sys.argv[1] if len(sys.argv) > 1 else "gene_effect.csv"
CMP = sys.argv[2] if len(sys.argv) > 2 else "model_list_latest.csv.gz"
OUT = sys.argv[3] if len(sys.argv) > 3 else "ws22_dph6_specificity.json"

ESSENTIAL_CUT = -0.5
DPH = ["DPH1", "DPH2", "DPH3", "DPH5", "DPH6", "DPH7"]
HAEM = "Haematopoietic and Lymphoid"


def main():
    cmp_map = {}
    with gzip.open(CMP, "rt", encoding="utf-8", errors="replace") as fh:
        for row in csv.DictReader(fh):
            b = (row.get("BROAD_ID") or "").strip()
            if re.match(r"ACH-\d{6}$", b):
                cmp_map[b] = (row.get("tissue") or "").strip()

    with open(MATRIX, "r", newline="") as fh:
        rdr = csv.reader(fh)
        header = next(rdr)
        syms = [g.split(" (")[0] for g in header[1:]]
        cols = {syms.index(g): g for g in DPH if g in syms}
        ids, rows = [], []
        for row in rdr:
            if not row or not row[0]:
                continue
            lid = row[0].strip()
            if lid not in cmp_map:
                continue
            vals = {}
            for j, g in cols.items():
                try:
                    vals[g] = float(row[j + 1])
                except (ValueError, IndexError, TypeError):
                    pass
            if len(vals) == len(cols):
                ids.append(lid)
                rows.append(vals)
    genes = sorted(cols.values())
    M = np.array([[r[g] for g in genes] for r in rows], dtype=np.float64)
    is_haem = np.array([cmp_map[i] == HAEM for i in ids])
    print(f"{len(ids)} lines with all {len(genes)} DPH genes, {int(is_haem.sum())} haematopoietic",
          file=sys.stderr)

    gi = {g: i for i, g in enumerate(genes)}
    d6 = M[:, gi["DPH6"]]

    # ---- 1. does DPH6 move with its pathway neighbours? ----
    corrs = {}
    for g in genes:
        if g == "DPH6":
            continue
        corrs[g] = float(np.corrcoef(d6, M[:, gi[g]])[0, 1])
    print("DPH6 correlation with pathway members:", file=sys.stderr)
    for g, c in sorted(corrs.items(), key=lambda kv: -abs(kv[1])):
        print(f"  {g}: r={c:+.3f}", file=sys.stderr)

    # ---- 2. does the enrichment survive adjusting for the rest of the pathway? ----
    others = [g for g in genes if g != "DPH6"]
    pathway_mean = M[:, [gi[g] for g in others]].mean(axis=1)

    def ols_coef(y, X):
        Xi = np.linalg.pinv(X.T @ X)
        beta = Xi @ X.T @ y
        resid = y - X @ beta
        dof = X.shape[0] - X.shape[1]
        s2 = (resid ** 2).sum() / dof
        se = np.sqrt(np.diag(Xi) * s2)
        return beta, se, dof

    # unadjusted: d6 ~ haem
    X1 = np.column_stack([np.ones(len(d6)), is_haem.astype(float)])
    b1, s1, dof1 = ols_coef(d6, X1)
    t1 = b1[1] / s1[1]
    p1 = math.erfc(abs(t1) / math.sqrt(2.0))

    # adjusted: d6 ~ haem + pathway_mean
    X2 = np.column_stack([np.ones(len(d6)), is_haem.astype(float), pathway_mean])
    b2, s2_, dof2 = ols_coef(d6, X2)
    t2 = b2[1] / s2_[1]
    p2 = math.erfc(abs(t2) / math.sqrt(2.0))

    # how much of the haem coefficient survives?
    retained = (b2[1] / b1[1]) if b1[1] != 0 else float("nan")

    # ---- 3. is DPH6's enrichment greater than DPH5's? ----
    def haem_effect(g):
        col = M[:, gi[g]]
        h = col[is_haem]
        o = col[~is_haem]
        se = math.sqrt(h.var(ddof=1) / len(h) + o.var(ddof=1) / len(o))
        t = (h.mean() - o.mean()) / se if se > 0 else float("nan")
        return {"mean_haem": float(h.mean()), "mean_other": float(o.mean()),
                "diff": float(h.mean() - o.mean()), "t": float(t),
                "p": math.erfc(abs(t) / math.sqrt(2.0)) if np.isfinite(t) else None}

    per_gene_effect = {g: haem_effect(g) for g in genes}

    verdict = None
    if p2 < 0.05 and retained > 0.6:
        verdict = ("DPH6-SPECIFIC: the haematopoietic enrichment survives adjusting for the rest of "
                   "the diphthamide pathway, so DPH6 carries signal beyond its neighbours")
    elif p2 >= 0.05:
        verdict = ("PATHWAY-LEVEL: the enrichment does not survive adjusting for the other DPH genes, "
                   "so the finding is that the diphthamide pathway is enriched, not DPH6 specifically")
    else:
        verdict = ("PARTIAL: the enrichment attenuates but does not vanish when the pathway is "
                   "controlled for")

    out = {
        "dataset": {
            "matrix": "DepMap Public 26Q3 Chronos gene effect",
            "lineage": "Cell Model Passports",
            "n_lines": int(len(ids)),
            "n_haematopoietic": int(is_haem.sum()),
            "genes": genes,
        },
        "dph6_correlation_with_pathway": corrs,
        "unadjusted_haem_effect": {
            "coef": float(b1[1]), "se": float(s1[1]), "t": float(t1), "p": float(p1),
        },
        "adjusted_for_pathway_mean": {
            "coef": float(b2[1]), "se": float(s2_[1]), "t": float(t2), "p": float(p2),
            "pathway_mean_coef": float(b2[2]),
            "fraction_of_effect_retained": float(retained),
        },
        "per_gene_haem_effect": per_gene_effect,
        "verdict": verdict,
        "why_this_matters": (
            "WS16 reported DPH6 at 2.37x but DPH5 (1.59x) and DPH2 (1.50x) are also nominally "
            "enriched. If the whole pathway moves together, the finding is about diphthamide, not "
            "about DPH6. This separates the two readings."
        ),
        "honesty_limitations": [
            "Adjusting for the pathway mean is a crude control; the members are not independent measurements.",
            "Correlation between pathway members can arise from shared lineage effects rather than shared mechanism.",
            "A pathway-level finding is still consistent with the tagraxofusp mechanism; it is simply a broader claim than a gene-level one.",
            "Cell lines are not tumours.",
            "Not medical advice.",
        ],
        "medical_advice": False,
        "created_at": "2026-12-03",
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print()
    print(f"unadjusted haem effect on DPH6: coef {b1[1]:+.4f}  t {t1:+.2f}  p {p1:.2e}")
    print(f"adjusted for pathway mean:      coef {b2[1]:+.4f}  t {t2:+.2f}  p {p2:.2e}")
    print(f"fraction of effect retained:    {retained:.2f}")
    print()
    print("per-gene haematopoietic effect:")
    for g, v in sorted(per_gene_effect.items(), key=lambda kv: kv[1]["diff"]):
        print(f"  {g:6} diff={v['diff']:+.4f}  t={v['t']:+.2f}  p={v['p']:.2e}")
    print()
    print(f"VERDICT: {verdict}")
    print(f"\nwrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
