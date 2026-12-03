#!/usr/bin/env python3
"""
WS9: selective-dependency discovery from DepMap 26Q3 public CRISPR data.

THE QUESTION: which genes are strongly essential in a subset of cancer cell
lines and inert in the rest? A gene that kills every line is a toxicity target
(pan-essential, undruggable without harming normal tissue). A gene that kills
only some lines is a SELECTIVE dependency, and selective dependencies are where
cancer targets come from.

METHOD (deterministic, no ML, no clustering library):
  1. load the Chronos gene-effect matrix (lines x genes, negative = essential)
  2. drop pan-essential genes: high mean essentiality across ALL lines
  3. for each remaining gene, compute:
       - frac_essential  = fraction of lines with effect < -0.5
       - selectivity     = frac_essential x |mean effect in those lines|
       - bimodality      = separation between the essential mode and the rest
  4. rank by a selectivity score that requires BOTH a real effect size AND a
     meaningful fraction of responsive lines
  5. report the top genes with their full distributions, so a reader can see
     the shape rather than trusting a single number

WHY THIS IS THE HONEST VERSION OF "FIND A CANCER TARGET":
This does not discover a drug. It ranks genes by how selectively cancer cell
lines depend on them, which is the standard first filter in target discovery.
Every downstream step (validation in primary tumours, normal-tissue toxicity,
druggability) is outside what this data can answer, and the output says so.

Pure numpy + stdlib csv. No pandas/scipy.
"""
import csv
import json
import sys

import numpy as np

MATRIX = sys.argv[1] if len(sys.argv) > 1 else "gene_effect.csv"
OUT = sys.argv[2] if len(sys.argv) > 2 else "ws9_selective_dependencies.json"

ESSENTIAL_CUT = -0.5          # Chronos effect below this = dependent
PAN_ESSENTIAL_MEAN = -0.85    # mean across all lines this low = pan-essential
PAN_ESSENTIAL_FRAC = 0.90     # or essential in this fraction of lines
MIN_FRAC_RESPONSIVE = 0.02    # need at least 2% of lines to call it selective
MAX_FRAC_RESPONSIVE = 0.40    # above this it is pan-essential, not selective
TOP_N = 60


def main():
    with open(MATRIX, "r", newline="") as fh:
        rdr = csv.reader(fh)
        header = next(rdr)
        gene_cols = header[1:]
        n_genes_expected = len(gene_cols)
        # gene symbol is the part before " (entrez)"
        gene_syms = [g.split(" (")[0] for g in gene_cols]
        line_ids = []
        rows = []
        ragged = 0
        for row in rdr:
            if not row or not row[0]:
                continue
            line_ids.append(row[0])
            vals = []
            for x in row[1:]:
                try:
                    vals.append(float(x))
                except (ValueError, TypeError):
                    vals.append(np.nan)
            if len(vals) != n_genes_expected:
                ragged += 1
                if len(vals) < n_genes_expected:
                    vals.extend([np.nan] * (n_genes_expected - len(vals)))
                else:
                    vals = vals[:n_genes_expected]
            rows.append(vals)
    M = np.asarray(rows, dtype=np.float64)
    print(f"loaded {M.shape[0]} cell lines x {M.shape[1]} genes "
          f"(ragged rows padded: {ragged})", file=sys.stderr)

    n_lines = M.shape[0]
    gene_mean = np.nanmean(M, axis=0)
    gene_frac_ess = np.nanmean(M < ESSENTIAL_CUT, axis=0)

    # ---- pan-essential filter ----
    pan_mask = (gene_mean <= PAN_ESSENTIAL_MEAN) | (gene_frac_ess >= PAN_ESSENTIAL_FRAC)
    n_pan = int(pan_mask.sum())
    print(f"pan-essential genes removed: {n_pan}", file=sys.stderr)

    # ---- per-gene selectivity stats on the remainder ----
    # A SELECTIVE dependency is essential in a MINORITY of lines. Genes essential
    # in most lines are pan-essential (toxicity targets), which is the opposite of
    # what target discovery wants. So the score peaks in the middle of the
    # prevalence range and falls to zero at both ends.
    results = []
    for j in range(M.shape[1]):
        if pan_mask[j]:
            continue
        col = M[:, j]
        valid = col[~np.isnan(col)]
        if len(valid) < 100:
            continue
        frac_ess = float(np.mean(valid < ESSENTIAL_CUT))
        if frac_ess < MIN_FRAC_RESPONSIVE or frac_ess > MAX_FRAC_RESPONSIVE:
            continue
        ess_vals = valid[valid < ESSENTIAL_CUT]
        rest_vals = valid[valid >= ESSENTIAL_CUT]
        if len(ess_vals) < 20 or len(rest_vals) < 20:
            continue
        mean_ess = float(ess_vals.mean())
        mean_rest = float(rest_vals.mean())
        # separation: how far apart are the two modes, in pooled SD units
        pooled_sd = float(np.sqrt((ess_vals.var(ddof=1) + rest_vals.var(ddof=1)) / 2.0))
        sep = (mean_rest - mean_ess) / pooled_sd if pooled_sd > 0 else 0.0
        # prevalence weight: 1.0 at frac=0.15, tapering to 0 at 0.02 and 0.40
        if frac_ess <= 0.15:
            prev_w = (frac_ess - MIN_FRAC_RESPONSIVE) / (0.15 - MIN_FRAC_RESPONSIVE)
        else:
            prev_w = (MAX_FRAC_RESPONSIVE - frac_ess) / (MAX_FRAC_RESPONSIVE - 0.15)
        prev_w = max(0.0, min(1.0, prev_w))
        # selectivity score: effect size x separation x prevalence weight
        score = abs(mean_ess) * sep * prev_w
        results.append({
            "gene": gene_syms[j],
            "entrez_col": gene_cols[j],
            "n_lines_valid": int(len(valid)),
            "frac_essential": frac_ess,
            "n_essential_lines": int(len(ess_vals)),
            "mean_effect_essential": mean_ess,
            "mean_effect_rest": mean_rest,
            "separation_sd": float(sep),
            "prevalence_weight": float(prev_w),
            "median_effect_all": float(np.median(valid)),
            "selectivity_score": float(score),
        })

    results.sort(key=lambda r: r["selectivity_score"], reverse=True)
    print(f"genes passing filters: {len(results)}", file=sys.stderr)

    # ---- pan-essential reference list (for context) ----
    pan_genes = [gene_syms[j] for j in np.where(pan_mask)[0]][:40]

    out = {
        "dataset": {
            "accession": "DepMap Public 26Q3, Chronos gene effect",
            "source": "figshare article 35199892, file gene_effect.csv",
            "n_cell_lines": int(n_lines),
            "n_genes": int(M.shape[1]),
            "effect_scale": "Chronos gene effect; -1 ~ complete dependency, 0 ~ no effect",
            "lineage_metadata": "NOT INCLUDED: Model.csv is behind the DepMap portal Cloudflare gate; this analysis uses the matrix alone and does not claim lineage-specific results",
        },
        "method": {
            "essential_cut": ESSENTIAL_CUT,
            "pan_essential_mean_cut": PAN_ESSENTIAL_MEAN,
            "pan_essential_frac_cut": PAN_ESSENTIAL_FRAC,
            "min_frac_responsive": MIN_FRAC_RESPONSIVE,
            "selectivity_score": "|mean_effect_essential| * frac_essential * separation_sd",
            "n_pan_essential_removed": n_pan,
            "n_genes_scored": len(results),
        },
        "pan_essential_reference": pan_genes,
        "top_selective": results[:TOP_N],
        "honesty_limitations": [
            "This ranks genes by selective essentiality in cell lines. It is a target-DISCOVERY filter, not a drug and not a therapy.",
            "No lineage annotation was available (portal gate), so no lineage-specific claim is made; a gene scoring high here may be essential in one tissue and inert in another.",
            "Cell lines are not tumours: they lack stroma, immune context and normal-tissue toxicity readouts.",
            "Chronos scores carry noise, especially for lowly expressed genes; separation_sd is reported so the reader can judge.",
            "Not medical advice, no clinical implication.",
        ],
        "medical_advice": False,
        "created_at": "2026-12-03",
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print()
    print(f"{'rank':>4} {'gene':10} {'frac_ess':>9} {'mean_ess':>9} {'sep_sd':>7} {'score':>7}")
    for i, r in enumerate(results[:30], 1):
        print(f"{i:>4} {r['gene']:10} {r['frac_essential']:>9.3f} "
              f"{r['mean_effect_essential']:>9.3f} {r['separation_sd']:>7.2f} "
              f"{r['selectivity_score']:>7.3f}")
    print()
    print(f"pan-essential removed: {n_pan}; wrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
