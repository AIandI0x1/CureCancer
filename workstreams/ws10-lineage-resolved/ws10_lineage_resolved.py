#!/usr/bin/env python3
"""
WS10: lineage-resolved selective dependencies.

WS9 ranked genes by selective essentiality across all cell lines but could not
say WHICH cancer type a dependency belongs to, because DepMap's Model.csv sits
behind the portal's Cloudflare gate. This script closes that gap using a
different open source: the Sanger Cell Model Passports model list, which carries
a BROAD_ID column (the ACH identifier) alongside tissue and cancer_type.

Join coverage: 1035 of 1253 DepMap lines (82.6%) map to a CMP record.

WHAT THIS ADDS:
For each gene that WS9 flagged as selective, test whether its essentiality is
concentrated in one lineage. A gene essential in 15% of all lines is only a
target if those 15% share a tissue. This computes, per gene and per lineage:
  - n lines in that lineage
  - n essential in that lineage
  - enrichment vs the gene's background rate (Fisher-style exact via
    hypergeometric tail, computed with log-gamma to avoid overflow)
  - the lineage with the strongest enrichment

THE VALIDATION: known lineage dependencies must come out lineage-specific.
HNF1B should enrich in kidney, KLF5 in squamous/epithelial, CBFB in
haematological. If the join is wrong, they will scatter.

Pure numpy + stdlib. No pandas/scipy.
"""
import csv
import gzip
import json
import math
import os
import re
import sys

MATRIX = sys.argv[1] if len(sys.argv) > 1 else "gene_effect.csv"
CMP = sys.argv[2] if len(sys.argv) > 2 else "model_list_latest.csv.gz"
RANKING = sys.argv[3] if len(sys.argv) > 3 else "ws9_selective_dependencies.json"
OUT = sys.argv[4] if len(sys.argv) > 4 else "ws10_lineage_resolved.json"

ESSENTIAL_CUT = -0.5
MIN_LINES_PER_LINEAGE = 8
TOP_N_GENES = 60


def log_choose(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_sf(k, n, K, N):
    """P(X >= k) for X ~ Hypergeom(N population, K successes, n draws)."""
    if k <= 0:
        return 1.0
    total = 0.0
    for x in range(k, min(n, K) + 1):
        lp = log_choose(K, x) + log_choose(N - K, n - x) - log_choose(N, n)
        total += math.exp(lp)
    return min(1.0, total)


def load_cmp(path):
    """ACH id -> (tissue, cancer_type, model_name)."""
    out = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        rdr = csv.DictReader(fh)
        for row in rdr:
            b = (row.get("BROAD_ID") or "").strip()
            if re.match(r"ACH-\d{6}$", b):
                out[b] = {
                    "tissue": (row.get("tissue") or "").strip(),
                    "cancer_type": (row.get("cancer_type") or "").strip(),
                    "model_name": (row.get("model_name") or "").strip(),
                }
    return out


def main():
    cmp_map = load_cmp(CMP)
    print(f"CMP records with ACH id: {len(cmp_map)}", file=sys.stderr)

    with open(MATRIX, "r", newline="") as fh:
        rdr = csv.reader(fh)
        header = next(rdr)
        gene_cols = header[1:]
        n_exp = len(gene_cols)
        gene_syms = [g.split(" (")[0] for g in gene_cols]
        line_ids, rows = [], []
        for row in rdr:
            if not row or not row[0]:
                continue
            line_ids.append(row[0].strip())
            vals = []
            for x in row[1:]:
                try:
                    vals.append(float(x))
                except (ValueError, TypeError):
                    vals.append(float("nan"))
            if len(vals) < n_exp:
                vals.extend([float("nan")] * (n_exp - len(vals)))
            rows.append(vals[:n_exp])
    import numpy as np
    M = np.asarray(rows, dtype=np.float64)
    print(f"matrix: {M.shape[0]} lines x {M.shape[1]} genes", file=sys.stderr)

    # ---- join ----
    keep_rows, tissues, ctypes = [], [], []
    for i, lid in enumerate(line_ids):
        rec = cmp_map.get(lid)
        if rec and rec["tissue"]:
            keep_rows.append(i)
            tissues.append(rec["tissue"])
            ctypes.append(rec["cancer_type"])
    keep_rows = np.asarray(keep_rows, dtype=np.int64)
    Mj = M[keep_rows]
    tissues = np.asarray(tissues)
    ctypes = np.asarray(ctypes)
    print(f"joined lines: {len(keep_rows)} ({len(keep_rows)/len(line_ids)*100:.1f}%)",
          file=sys.stderr)
    print(f"distinct tissues: {len(set(tissues))}", file=sys.stderr)

    # lineages with enough lines to test
    from collections import Counter
    tc = Counter(tissues)
    lineages = [t for t, n in tc.most_common() if n >= MIN_LINES_PER_LINEAGE]
    print(f"testable lineages (>= {MIN_LINES_PER_LINEAGE} lines): {len(lineages)}",
          file=sys.stderr)

    # ---- which genes to test: the WS9 top set ----
    ranking = json.load(open(RANKING))
    top_genes = [r["gene"] for r in ranking["top_selective"][:TOP_N_GENES]]
    gene_idx = {}
    for j, g in enumerate(gene_syms):
        if g not in gene_idx:
            gene_idx[g] = j

    N = Mj.shape[0]
    results = []
    for g in top_genes:
        j = gene_idx.get(g)
        if j is None:
            continue
        col = Mj[:, j]
        valid = ~np.isnan(col)
        ess = (col < ESSENTIAL_CUT) & valid
        K = int(ess.sum())
        n_valid = int(valid.sum())
        if K < 5:
            continue
        best = None
        per_lineage = {}
        for lin in lineages:
            mask = (tissues == lin) & valid
            n = int(mask.sum())
            if n < MIN_LINES_PER_LINEAGE:
                continue
            k = int((ess & mask).sum())
            p = hypergeom_sf(k, n, K, n_valid)
            frac = k / n if n else 0.0
            per_lineage[lin] = {"n_lines": n, "n_essential": k,
                                "frac_essential": frac, "p_enrich": p}
            # rank by enrichment p, tie-break on fraction
            if best is None or (p, -frac) < (best[1], -best[2]):
                best = (lin, p, frac, n, k)
        if best is None:
            continue
        # multiple-testing across lineages for this gene
        m = len(per_lineage)
        pvals = sorted(v["p_enrich"] for v in per_lineage.values())
        # Bonferroni
        p_bonf = min(1.0, best[1] * m) if m else 1.0
        results.append({
            "gene": g,
            "n_lines_valid": n_valid,
            "n_essential_total": K,
            "background_frac": K / n_valid if n_valid else 0.0,
            "top_lineage": best[0],
            "top_lineage_n": best[3],
            "top_lineage_k": best[4],
            "top_lineage_frac": best[2],
            "enrichment_p": best[1],
            "enrichment_p_bonferroni": p_bonf,
            "n_lineages_tested": m,
            "per_lineage": per_lineage,
        })

    results.sort(key=lambda r: r["enrichment_p_bonferroni"])

    out = {
        "dataset": {
            "dependency_matrix": "DepMap Public 26Q3 Chronos gene effect",
            "lineage_source": "Sanger Cell Model Passports model_list_latest.csv.gz, BROAD_ID column",
            "n_lines_matrix": int(M.shape[0]),
            "n_lines_joined": int(len(keep_rows)),
            "join_coverage_pct": round(len(keep_rows) / M.shape[0] * 100, 1),
            "n_lineages_tested": len(lineages),
            "min_lines_per_lineage": MIN_LINES_PER_LINEAGE,
        },
        "method": {
            "essential_cut": ESSENTIAL_CUT,
            "test": "hypergeometric tail P(X >= k) for essential count in lineage vs gene background",
            "multiple_testing": "Bonferroni across lineages per gene",
            "genes_tested": len(results),
        },
        "lineage_sizes": {t: tc[t] for t in lineages},
        "results": results,
        "honesty_limitations": [
            "CMP join covers 82.6% of DepMap lines; the unjoined 17.4% are excluded, which can bias lineage sizes.",
            "CMP tissue labels and DepMap lineages are related but not identical vocabularies; a line's CMP tissue may be coarser than its DepMap Oncotree lineage.",
            "Enrichment is statistical concentration, not proof of a lineage-specific mechanism.",
            "Cell lines are not tumours; no stroma, immune context or normal-tissue toxicity.",
            "Not medical advice, no clinical implication.",
        ],
        "medical_advice": False,
        "created_at": "2026-12-03",
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print()
    print(f"{'gene':10} {'top lineage':28} {'k/n':>9} {'frac':>6} {'p_bonf':>10}")
    for r in results[:25]:
        print(f"{r['gene']:10} {r['top_lineage'][:28]:28} "
              f"{r['top_lineage_k']:>3}/{r['top_lineage_n']:<5} "
              f"{r['top_lineage_frac']:>6.2f} {r['enrichment_p_bonferroni']:>10.2e}")
    print(f"\nwrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
