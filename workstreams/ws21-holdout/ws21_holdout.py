#!/usr/bin/env python3
"""
WS21: held-out validation of the selectivity ranking itself.

WHY THIS EXISTS:
Every downstream workstream (WS10 lineage, WS11 window, WS12 de-duplication, WS14
co-essentiality, WS16 DPH6, WS20 two-gate) rests on the WS9 selectivity ranking.
That ranking was computed once, on all 1,253 lines, and validated against
published biology. But published-biology recovery is a weak test: a method can
recover famous genes and still be fitting noise for the rest.

The stronger question is whether the ranking REPLICATES. Split the lines in half,
compute the selectivity score independently on each half, and ask whether a
gene's score in one half predicts its score in the other. If it does not, the
ranking is noise dressed as a ranking and everything downstream inherits that.

METHOD:
  1. split lines deterministically into two halves (seeded shuffle)
  2. compute the WS9 selectivity score on each half independently
  3. correlate the two score vectors across genes (Spearman, rank-based)
  4. report replication for: all scored genes, the top 60, and the top 20
  5. also report how many genes appear in both halves' top 60

A high overall rank correlation means the score is measuring something stable.
A high top-60 overlap means the *ranking* is stable where it matters.

CONTROLS:
  - a null: shuffle the gene labels in one half and re-correlate. This gives the
    correlation expected by chance, so the observed value can be judged against it.

Pure numpy + stdlib.
"""
import csv
import json
import math
import sys

import numpy as np

MATRIX = sys.argv[1] if len(sys.argv) > 1 else "gene_effect.csv"
OUT = sys.argv[2] if len(sys.argv) > 2 else "ws21_holdout.json"

ESSENTIAL_CUT = -0.5
PAN_ESSENTIAL_MEAN = -0.85
PAN_ESSENTIAL_FRAC = 0.90
MIN_FRAC_RESPONSIVE = 0.02
MAX_FRAC_RESPONSIVE = 0.40
SEED = 20261203


def selectivity_scores(M):
    """WS9 selectivity score per gene, computed on whatever lines are passed in.

    Identical formula to ws9_selective_dependencies.py so this is a genuine
    held-out test of that method rather than a different method.
    """
    n_lines = M.shape[0]
    gene_mean = np.nanmean(M, axis=0)
    gene_frac = np.nanmean(M < ESSENTIAL_CUT, axis=0)
    pan = (gene_mean <= PAN_ESSENTIAL_MEAN) | (gene_frac >= PAN_ESSENTIAL_FRAC)

    scores = np.full(M.shape[1], np.nan)
    for j in range(M.shape[1]):
        if pan[j]:
            continue
        col = M[:, j]
        valid = col[~np.isnan(col)]
        if len(valid) < max(50, n_lines * 0.4):
            continue
        fe = float(np.mean(valid < ESSENTIAL_CUT))
        if fe < MIN_FRAC_RESPONSIVE or fe > MAX_FRAC_RESPONSIVE:
            continue
        ev = valid[valid < ESSENTIAL_CUT]
        rv = valid[valid >= ESSENTIAL_CUT]
        if len(ev) < 10 or len(rv) < 10:
            continue
        sd = float(np.sqrt((ev.var(ddof=1) + rv.var(ddof=1)) / 2.0))
        sep = (rv.mean() - ev.mean()) / sd if sd > 0 else 0.0
        if fe <= 0.15:
            pw = (fe - MIN_FRAC_RESPONSIVE) / (0.15 - MIN_FRAC_RESPONSIVE)
        else:
            pw = (MAX_FRAC_RESPONSIVE - fe) / (MAX_FRAC_RESPONSIVE - 0.15)
        pw = max(0.0, min(1.0, pw))
        scores[j] = abs(ev.mean()) * sep * pw
    return scores


def spearman(a, b):
    """Rank correlation for two vectors with no NaNs."""
    ra = np.argsort(np.argsort(a)).astype(np.float64)
    rb = np.argsort(np.argsort(b)).astype(np.float64)
    if ra.std() == 0 or rb.std() == 0:
        return float("nan")
    return float(np.corrcoef(ra, rb)[0, 1])


def main():
    with open(MATRIX, "r", newline="") as fh:
        rdr = csv.reader(fh)
        header = next(rdr)
        syms = [g.split(" (")[0] for g in header[1:]]
        n_exp = len(syms)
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
    print(f"matrix: {M.shape[0]} lines x {M.shape[1]} genes", file=sys.stderr)

    rng = np.random.default_rng(SEED)
    idx = rng.permutation(M.shape[0])
    half = M.shape[0] // 2
    A, B = M[idx[:half]], M[idx[half:2 * half]]
    print(f"split: {A.shape[0]} + {B.shape[0]} lines", file=sys.stderr)

    sA = selectivity_scores(A)
    sB = selectivity_scores(B)
    both = ~np.isnan(sA) & ~np.isnan(sB)
    n_both = int(both.sum())
    print(f"genes scored in both halves: {n_both}", file=sys.stderr)

    if n_both < 100:
        print("FATAL: too few genes scored in both halves", file=sys.stderr)
        sys.exit(2)

    a = sA[both]
    b = sB[both]
    names = [syms[i] for i in np.where(both)[0]]

    rho_all = spearman(a, b)

    # top-N overlap
    def top_overlap(n):
        ia = set(np.argsort(a)[::-1][:n])
        ib = set(np.argsort(b)[::-1][:n])
        return len(ia & ib), sorted(names[i] for i in (ia & ib))

    ov60, genes60 = top_overlap(60)
    ov20, genes20 = top_overlap(20)
    ov200, _ = top_overlap(200)

    # null control: shuffle one half's scores against gene labels
    rng2 = np.random.default_rng(SEED + 1)
    null_rhos = []
    for _ in range(200):
        perm = rng2.permutation(len(b))
        null_rhos.append(spearman(a, b[perm]))
    null_rhos = np.asarray(null_rhos)

    # also: is the top-60 overlap better than chance?
    # expected overlap of two random 60-subsets from n_both genes = 60*60/n_both
    expected_overlap = 60 * 60 / n_both

    # ---- per-gene replication for the leads this chain has built on ----
    # A gene can be in the full-data top 60 and still be unstable under
    # resampling. That matters more than the aggregate correlation: the whole
    # downstream chain (WS14, WS16, WS20) rests on specific named genes.
    LEADS = ["DPH6", "C3orf38", "NMNAT1", "RFK", "ATIC", "GART", "MTHFD1",
             "ELMO2", "KLF5", "CBFB", "ATP1B3"]
    name_to_i = {n: i for i, n in enumerate(names)}
    rank_a = np.argsort(np.argsort(a)[::-1]) + 1   # 1 = highest score
    rank_b = np.argsort(np.argsort(b)[::-1]) + 1
    lead_diag = {}
    for g in LEADS:
        i = name_to_i.get(g)
        if i is None:
            lead_diag[g] = {"present": False}
            continue
        lead_diag[g] = {
            "present": True,
            "rank_half_A": int(rank_a[i]),
            "rank_half_B": int(rank_b[i]),
            "in_top60_A": bool(rank_a[i] <= 60),
            "in_top60_B": bool(rank_b[i] <= 60),
            "in_top60_both": bool(rank_a[i] <= 60 and rank_b[i] <= 60),
            "rank_swing": int(abs(int(rank_a[i]) - int(rank_b[i]))),
        }

    out = {
        "dataset": {
            "matrix": "DepMap Public 26Q3 Chronos gene effect",
            "n_lines_total": int(M.shape[0]),
            "n_lines_half_A": int(A.shape[0]),
            "n_lines_half_B": int(B.shape[0]),
            "n_genes_scored_both": n_both,
            "split_seed": SEED,
        },
        "method": {
            "score": "identical formula to ws9_selective_dependencies.py (|mean effect in responsive| x separation x prevalence weight)",
            "replication_metric": "Spearman rank correlation of the two independently computed score vectors",
            "top_overlap": "intersection of each half's top-N genes",
        },
        "replication": {
            "spearman_all_genes": rho_all,
            "top20_overlap": ov20,
            "top60_overlap": ov60,
            "top200_overlap": ov200,
            "top60_overlap_expected_by_chance": expected_overlap,
            "top60_overlap_ratio_vs_chance": (ov60 / expected_overlap) if expected_overlap else None,
            "top20_genes_in_both": genes20,
            "top60_genes_in_both": genes60,
        },
        "lead_replication": lead_diag,
        "null_control": {
            "n_permutations": len(null_rhos),
            "null_mean_rho": float(null_rhos.mean()),
            "null_p95_rho": float(np.percentile(null_rhos, 95)),
            "null_max_rho": float(null_rhos.max()),
            "observed_exceeds_null_max": bool(rho_all > null_rhos.max()),
        },
        "verdict": None,
        "honesty_limitations": [
            "Halves share the same underlying biology, so replication is expected to some degree; the null control is what separates real structure from chance.",
            "Splitting lines in half halves the power of each score, so replication here is a lower bound on the full-data ranking's stability.",
            "Spearman on all scored genes is dominated by the large mass of low-scoring genes; the top-N overlap is the metric that matters for a candidate list.",
            "This tests stability, not correctness. A stably wrong ranking would replicate perfectly.",
            "Cell lines are not tumours.",
            "Not medical advice.",
        ],
        "medical_advice": False,
        "created_at": "2026-12-03",
    }

    # verdict logic stated up front
    if rho_all > null_rhos.max() and ov60 > expected_overlap * 3:
        out["verdict"] = ("REPLICATES: the selectivity ranking computed on one half of the lines "
                          "predicts the ranking on the other half well above chance")
    elif rho_all > null_rhos.max():
        out["verdict"] = ("WEAK: the score replicates above chance overall but the top-60 list does "
                          "not overlap much better than chance, so the candidate list is unstable")
    else:
        out["verdict"] = ("DOES NOT REPLICATE: the score computed on one half does not predict the "
                          "other half above chance, so the ranking is not a stable measurement")

    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    r = out["replication"]
    print()
    print(f"Spearman (all {n_both} genes): {rho_all:+.4f}")
    print(f"null control: mean {null_rhos.mean():+.4f}  p95 {np.percentile(null_rhos,95):+.4f}  max {null_rhos.max():+.4f}")
    print(f"top-20 overlap: {ov20}/20")
    print(f"top-60 overlap: {ov60}/60  (chance {expected_overlap:.1f}, ratio {ov60/expected_overlap:.1f}x)")
    print(f"top-200 overlap: {ov200}/200")
    print()
    print()
    print("per-gene replication of the leads this chain rests on:")
    print(f"  {'gene':9} {'rankA':>6} {'rankB':>6} {'swing':>6} {'top60 both':>11}")
    for g, v in lead_diag.items():
        if not v.get("present"):
            print(f"  {g:9} not scored in both halves")
            continue
        print(f"  {g:9} {v['rank_half_A']:>6} {v['rank_half_B']:>6} {v['rank_swing']:>6} "
              f"{('YES' if v['in_top60_both'] else 'NO'):>11}")
    unstable = [g for g, v in lead_diag.items() if v.get("present") and not v["in_top60_both"]]
    print(f"\nleads NOT stable in both halves: {', '.join(unstable) if unstable else 'none'}")
    print(f"VERDICT: {out['verdict']}")
    print(f"\nwrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
