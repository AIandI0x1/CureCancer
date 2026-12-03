#!/usr/bin/env python3
"""
WS14: guilt-by-association for the two open leads (C3orf38, DPH6).

WHY THIS EXISTS:
WS13 left two genes genuinely unstudied as cancer dependencies: C3orf38 (an
uncharacterized open-reading-frame protein) and DPH6 (diphthamide biosynthesis).
"Unstudied" is not useful to a lab on its own. The question a lab asks next is
"what does it do?", and for an uncharacterized gene the standard way to answer
that from data is co-essentiality: genes in the same complex or pathway tend to
be essential in the same cell lines.

METHOD:
  1. for a query gene, take its Chronos gene-effect vector across all lines
  2. correlate (Pearson) against every other gene's vector
  3. rank by correlation; the top partners are the co-dependency neighbourhood
  4. report the neighbourhood, and check whether it is enriched for a coherent
     known process by looking at what the partners are

THE VALIDATION (this is what makes the output trustworthy):
Run the identical pipeline on genes whose function is not in doubt and check
that their neighbourhoods recover the right biology:
  ATIC   -> should pull purine biosynthesis partners (GART, PAICS, PPAT...)
  GART   -> same
  RFK    -> should pull riboflavin/flavin and nucleotide partners
If the known genes do not recover their own pathways, the method is not
measuring co-essentiality and the C3orf38/DPH6 neighbourhoods mean nothing.

Pure numpy + stdlib.
"""
import csv
import json
import sys

import numpy as np

MATRIX = sys.argv[1] if len(sys.argv) > 1 else "gene_effect.csv"
OUT = sys.argv[2] if len(sys.argv) > 2 else "ws14_coessentiality.json"

QUERIES = ["C3orf38", "DPH6", "ATIC", "GART", "RFK", "NMNAT1"]
TOP_N = 25
MIN_LINES = 200


def main():
    with open(MATRIX, "r", newline="") as fh:
        rdr = csv.reader(fh)
        header = next(rdr)
        gene_cols = header[1:]
        n_exp = len(gene_cols)
        syms = [g.split(" (")[0] for g in gene_cols]
        rows = []
        for row in rdr:
            if not row or not row[0]:
                continue
            vals = []
            for x in row[1:]:
                try:
                    vals.append(float(x))
                except (ValueError, TypeError):
                    vals.append(float("nan"))
            if len(vals) < n_exp:
                vals.extend([float("nan")] * (n_exp - len(vals)))
            rows.append(vals[:n_exp])
    M = np.asarray(rows, dtype=np.float64)
    n_lines, n_genes = M.shape
    print(f"matrix: {n_lines} lines x {n_genes} genes", file=sys.stderr)

    # gene symbol -> first column index
    idx = {}
    for j, s in enumerate(syms):
        if s not in idx:
            idx[s] = j

    # keep genes with enough non-missing values to correlate
    valid_counts = np.sum(~np.isnan(M), axis=0)
    usable = valid_counts >= MIN_LINES
    print(f"genes with >= {MIN_LINES} non-missing lines: {int(usable.sum())}", file=sys.stderr)

    # precompute column means over usable entries for fast correlation
    results = {}
    for q in QUERIES:
        j = idx.get(q)
        if j is None:
            print(f"  skip {q}: not in matrix", file=sys.stderr)
            continue
        qv = M[:, j]
        qmask = ~np.isnan(qv)
        if qmask.sum() < MIN_LINES:
            print(f"  skip {q}: only {int(qmask.sum())} lines", file=sys.stderr)
            continue

        # correlate query against all usable genes on the shared non-missing set
        corrs = np.full(n_genes, np.nan)
        for k in np.where(usable)[0]:
            if k == j:
                continue
            kv = M[:, k]
            m = qmask & ~np.isnan(kv)
            if m.sum() < MIN_LINES:
                continue
            a = qv[m]
            b = kv[m]
            sa, sb = a.std(), b.std()
            if sa == 0 or sb == 0:
                continue
            corrs[k] = float(np.corrcoef(a, b)[0, 1])

        order = np.argsort(np.where(np.isnan(corrs), -2.0, corrs))[::-1]
        top = []
        for k in order[:TOP_N + 1]:
            if k == j or np.isnan(corrs[k]):
                continue
            top.append({"gene": syms[k], "pearson_r": round(float(corrs[k]), 4)})
            if len(top) >= TOP_N:
                break

        results[q] = {
            "query": q,
            "n_lines_used": int(qmask.sum()),
            "top_partners": top,
            "top10_r_mean": round(float(np.mean([t["pearson_r"] for t in top[:10]])), 4) if top else None,
        }
        print(f"  {q}: top partners {', '.join(t['gene'] for t in top[:10])}", file=sys.stderr)

    # ---- validation: do known genes recover their own pathway? ----
    def has(partners, names):
        found = [p["gene"] for p in partners if p["gene"] in names]
        return found

    purine = {"GART", "PAICS", "PPAT", "PFAS", "PPA2", "PRPS1", "PRPS2",
              "ATIC", "MTHFD1", "MTHFD2", "SHMT2", "ADSL", "ADSS2", "IMPDH2"}
    validation = {}
    for q in ("ATIC", "GART"):
        if q in results:
            found = has(results[q]["top_partners"], purine)
            validation[q] = {
                "purine_pathway_partners_in_top25": found,
                "n_found": len(found),
                "passes": len(found) >= 2,
            }
    if "RFK" in results:
        flavin = {"RFK", "FLAD1", "SLC52A2", "SLC52A3", "NADSYN1", "NAMPT", "NMNAT1", "NMNAT3"}
        found = has(results["RFK"]["top_partners"], flavin)
        validation["RFK"] = {
            "flavin_nad_partners_in_top25": found,
            "n_found": len(found),
            "passes": len(found) >= 1,
        }

    all_pass = bool(validation) and all(v["passes"] for v in validation.values())

    out = {
        "dataset": {
            "matrix": "DepMap Public 26Q3 Chronos gene effect",
            "n_lines": int(n_lines),
            "n_genes": int(n_genes),
            "n_genes_usable": int(usable.sum()),
            "min_lines_for_correlation": MIN_LINES,
        },
        "method": {
            "similarity": "Pearson correlation of Chronos gene-effect vectors across shared non-missing lines",
            "top_n": TOP_N,
            "reading": "Genes in the same complex or pathway tend to be essential in the same lines, so a high correlation is a functional hint, not proof.",
        },
        "validation": {
            "checks": validation,
            "all_pass": all_pass,
            "reading": "ATIC and GART are de novo purine synthesis; RFK is flavin/NAD metabolism. If the method measures co-essentiality their neighbourhoods must contain pathway partners. If not, the C3orf38 and DPH6 neighbourhoods mean nothing.",
        },
        "queries": results,
        "honesty_limitations": [
            "Correlation of dependency profiles is a functional hint, not a mechanism. Two genes can correlate because they are co-essential for unrelated reasons.",
            "A gene with few dependent lines has a noisy profile; its correlations are weaker evidence.",
            "Chronos scores carry noise, especially for lowly expressed genes.",
            "Cell lines are not tumours; co-essentiality in lines need not hold in patients.",
            "This does not establish what C3orf38 or DPH6 do; it only says which genes they move with.",
            "Not medical advice.",
        ],
        "medical_advice": False,
        "created_at": "2026-12-03",
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print()
    print(f"=== VALIDATION (all_pass={all_pass}) ===")
    for q, v in validation.items():
        print(f"  {q}: {v}")
    print()
    for q in ("C3orf38", "DPH6"):
        if q in results:
            print(f"=== {q} top 15 partners ===")
            for t in results[q]["top_partners"][:15]:
                print(f"  {t['gene']:12} r={t['pearson_r']:+.3f}")
            print()
    print(f"wrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
