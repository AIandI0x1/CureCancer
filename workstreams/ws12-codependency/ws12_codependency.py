#!/usr/bin/env python3
"""
WS12: co-dependency structure — are the top hits independent vulnerabilities
or one pathway wearing several hats?

WHY THIS MATTERS FOR A LAB:
If ATIC, GART, MTHFD1 and RFK are all essential in the same cell lines, then
"four targets" is really one target with four names, and inhibiting any one of
them may be enough or may be redundant. If they are essential in DISJOINT sets
of lines, they are independent opportunities and a patient-stratified trial
could pick between them.

This is the question that decides whether a candidate list is a portfolio or a
duplicate, and it needs only the dependency matrix.

METHOD:
  1. take the WS11 top-window genes
  2. build each gene's binary essentiality vector across all lines
  3. compute pairwise Jaccard overlap of the essential-line sets
  4. cluster genes by overlap (single-linkage at a stated threshold)
  5. report, per cluster, how many lines are essential for the whole cluster
     vs for individual members, so redundancy is visible

THE VALIDATION: genes already known to sit in one pathway (de novo purine
synthesis: ATIC, GART, MTHFD1) must cluster together. If they do not, the
overlap measure is not capturing pathway structure and the clusters mean
nothing.

Pure numpy + stdlib.
"""
import csv
import json
import sys

import numpy as np

MATRIX = sys.argv[1] if len(sys.argv) > 1 else "gene_effect.csv"
WS11 = sys.argv[2] if len(sys.argv) > 2 else "ws11_therapeutic_window.json"
OUT = sys.argv[3] if len(sys.argv) > 3 else "ws12_codependency.json"

ESSENTIAL_CUT = -0.5
MIN_ESSENTIAL_LINES = 20
JACCARD_CLUSTER = 0.50
TOP_N = 40


def main():
    ws11 = json.load(open(WS11))
    genes = [r["gene"] for r in ws11["top_windows"][:TOP_N]]

    with open(MATRIX, "r", newline="") as fh:
        rdr = csv.reader(fh)
        header = next(rdr)
        gene_cols = header[1:]
        n_exp = len(gene_cols)
        syms = [g.split(" (")[0] for g in gene_cols]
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
    M = np.asarray(rows, dtype=np.float64)
    print(f"matrix: {M.shape[0]} lines x {M.shape[1]} genes", file=sys.stderr)

    idx = {}
    for j, s in enumerate(syms):
        if s not in idx:
            idx[s] = j

    # binary essentiality vectors
    present = [g for g in genes if g in idx]
    missing = [g for g in genes if g not in idx]
    E = {}
    for g in present:
        col = M[:, idx[g]]
        ess = np.zeros(M.shape[0], dtype=bool)
        valid = ~np.isnan(col)
        ess[valid] = col[valid] < ESSENTIAL_CUT
        if ess.sum() >= MIN_ESSENTIAL_LINES:
            E[g] = ess
    tested = list(E.keys())
    print(f"genes tested: {len(tested)} (missing from matrix: {missing})", file=sys.stderr)

    # pairwise Jaccard
    n = len(tested)
    J = np.zeros((n, n))
    for a in range(n):
        for b in range(a, n):
            A, B = E[tested[a]], E[tested[b]]
            union = (A | B).sum()
            inter = (A & B).sum()
            jac = inter / union if union else 0.0
            J[a, b] = J[b, a] = jac

    # single-linkage clustering at JACCARD_CLUSTER
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x, y):
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[ry] = rx

    for a in range(n):
        for b in range(a + 1, n):
            if J[a, b] >= JACCARD_CLUSTER:
                union(a, b)

    clusters = {}
    for a in range(n):
        clusters.setdefault(find(a), []).append(tested[a])

    cluster_out = []
    for root, members in clusters.items():
        if len(members) < 2:
            continue
        # how redundant: lines essential for >=2 members vs for exactly one
        stacked = np.vstack([E[g] for g in members])
        n_any = int(stacked.any(axis=0).sum())
        n_all = int(stacked.all(axis=0).sum())
        n_two_plus = int((stacked.sum(axis=0) >= 2).sum())
        cluster_out.append({
            "members": sorted(members),
            "n_members": len(members),
            "lines_essential_any_member": n_any,
            "lines_essential_all_members": n_all,
            "lines_essential_two_or_more": n_two_plus,
            "redundancy_fraction": (n_two_plus / n_any) if n_any else 0.0,
            "mean_pairwise_jaccard": float(np.mean([J[tested.index(a), tested.index(b)]
                                                    for i, a in enumerate(members)
                                                    for b in members[i + 1:]])),
        })
    cluster_out.sort(key=lambda c: c["mean_pairwise_jaccard"], reverse=True)

    singletons = [m[0] for m in clusters.values() if len(m) == 1]

    # ---- validation: purine pathway must cluster ----
    purine = ["ATIC", "GART", "MTHFD1"]
    purine_present = [g for g in purine if g in E]
    purine_jac = {}
    for i, a in enumerate(purine_present):
        for b in purine_present[i + 1:]:
            purine_jac[f"{a}-{b}"] = float(J[tested.index(a), tested.index(b)])
    purine_clustered = len(purine_present) >= 2 and all(
        v >= JACCARD_CLUSTER for v in purine_jac.values()) if purine_jac else False

    out = {
        "dataset": {
            "matrix": "DepMap Public 26Q3 Chronos gene effect",
            "n_lines": int(M.shape[0]),
            "n_genes_tested": len(tested),
            "genes_missing_from_matrix": missing,
        },
        "method": {
            "essential_cut": ESSENTIAL_CUT,
            "min_essential_lines": MIN_ESSENTIAL_LINES,
            "similarity": "Jaccard overlap of essential-line sets",
            "clustering": f"single-linkage at Jaccard >= {JACCARD_CLUSTER}",
        },
        "validation_purine_pathway": {
            "genes": purine_present,
            "pairwise_jaccard": purine_jac,
            "clustered_together": purine_clustered,
            "reading": "ATIC, GART and MTHFD1 are all in de novo purine / one-carbon metabolism. If the overlap measure captures pathway structure they must cluster. If they do not, the clusters below mean nothing.",
        },
        "clusters": cluster_out,
        "singletons": sorted(singletons),
        "pairwise_jaccard_matrix": {
            "genes": tested,
            "matrix": [[round(float(x), 3) for x in row] for row in J],
        },
        "honesty_limitations": [
            "Co-dependency means the same lines are sensitive; it does not prove the same mechanism.",
            "Two genes in one pathway can have low overlap if the pathway is buffered differently per lineage.",
            "Jaccard threshold 0.50 is a choice; the full pairwise matrix is included so a reader can re-cluster at any threshold.",
            "Cell lines are not tumours; co-dependency in lines need not hold in patients.",
            "Not medical advice.",
        ],
        "medical_advice": False,
        "created_at": "2026-12-03",
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print()
    print("=== VALIDATION: purine pathway ===")
    for k, v in purine_jac.items():
        print(f"  {k:16} Jaccard={v:.3f}")
    print(f"  clustered together: {purine_clustered}")
    print()
    print(f"=== CLUSTERS (Jaccard >= {JACCARD_CLUSTER}) ===")
    for c in cluster_out:
        print('  ' + ', '.join(c['members']))
        print('    mean Jaccard=%.3f  lines any=%d all=%d 2+=%d  redundancy=%.2f' % (
            c['mean_pairwise_jaccard'], c['lines_essential_any_member'],
            c['lines_essential_all_members'], c['lines_essential_two_or_more'],
            c['redundancy_fraction']))
    print()
    print(f"=== INDEPENDENT (singletons): {len(singletons)} ===")
    print("  " + ", ".join(sorted(singletons)))
    print(f"\nwrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
