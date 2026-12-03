#!/usr/bin/env python3
"""
WS5 part 1c: cell-type-resolved PIN1 test in GSE261807.

WHY THIS EXISTS:
Part 1b showed the pseudobulk PIN1 decrease collapses under global-shift
correction (-0.452 -> -0.063, p=0.714). But pseudobulk sums every nucleus, so
a change confined to ONE cell type is diluted by the others. That is the one
analysis that could still find a cell-autonomous PIN1 effect, and it is what
this script runs.

METHOD (no scanpy, no anndata, pure numpy):
  1. per nucleus, read counts for PIN1 plus a canonical marker panel
  2. assign each nucleus to a cell type by marker score (nearest-marker rule
     on log-normalised counts), restricted to nuclei with a confident call
  3. per donor per cell type, pseudobulk PIN1 and compute log2 CPM
  4. test PIN1 ~ group within each cell type, across donors
  5. report the cell-type composition per group, because a composition shift
     is the alternative explanation for any pseudobulk difference

MARKER PANEL:
  Excitatory neuron  SLC17A7, SNAP25
  Inhibitory neuron  GAD1, GAD2, SLC32A1
  Astrocyte          AQP4, GFAP, SLC1A2
  Microglia          P2RY12, CX3CR1, CSF1R
  Oligodendrocyte    MBP, PLP1, MOG, MAG, CLDN11
  OPC                PDGFRA, CSPG4

Honest limit: marker-rule assignment is cruder than clustering. It is used
because it needs no clustering library and is fully deterministic. A cell
type whose markers are ambiguous gets few nuclei and wide intervals, which
the output shows rather than hides.
"""
import gzip
import json
import os
import sys
from math import erf, sqrt

import numpy as np

DATA_DIR = sys.argv[1] if len(sys.argv) > 1 else "gse261807"
OUT = sys.argv[2] if len(sys.argv) > 2 else "ws5_gse261807_celltype.json"

SEED = 20261203
N_PERM = 5000
MIN_NUCLEI_PER_DONOR = 20

# feature row indices (1-based) in the GSE261807 features.tsv, verified once
GENE_ROW = {
    "PIN1": 30442,
    "SLC17A7": 31617, "SNAP25": 29314,
    "GAD1": 4715, "GAD2": 19127, "SLC32A1": 29657,
    "AQP4": 28750, "GFAP": 27727, "SLC1A2": 17513,
    "P2RY12": 6710, "CX3CR1": 5725, "CSF1R": 9810,
    "MBP": 29118, "PLP1": 14003, "MOG": 10543, "MAG": 31044, "CLDN11": 6850,
    "PDGFRA": 7574, "CSPG4": 24710,
}
ROW_TO_GENE = {v: k for k, v in GENE_ROW.items()}

CELL_TYPES = {
    "Excitatory": ["SLC17A7", "SNAP25"],
    "Inhibitory": ["GAD1", "GAD2", "SLC32A1"],
    "Astrocyte": ["AQP4", "GFAP", "SLC1A2"],
    "Microglia": ["P2RY12", "CX3CR1", "CSF1R"],
    "Oligodendrocyte": ["MBP", "PLP1", "MOG", "MAG", "CLDN11"],
    "OPC": ["PDGFRA", "CSPG4"],
}


def norm_sf(x):
    return 0.5 * (1.0 - erf(x / sqrt(2.0)))


def load_cells(prefix, data_dir):
    """Return dict gene -> (cell_idx array, count array) for one donor."""
    path = os.path.join(data_dir, "cells", f"{prefix}.tsv")
    rows, cols, vals = [], [], []
    with open(path, "r") as fh:
        for line in fh:
            p = line.split()
            if len(p) < 3:
                continue
            rows.append(int(p[0]))
            cols.append(int(p[1]) - 1)
            vals.append(float(p[2]))
    rows = np.asarray(rows, dtype=np.int64)
    cols = np.asarray(cols, dtype=np.int64)
    vals = np.asarray(vals, dtype=np.float64)
    out = {}
    for r in np.unique(rows):
        g = ROW_TO_GENE.get(int(r))
        if g is None:
            continue
        m = rows == r
        out[g] = (cols[m], vals[m])
    return out


def main():
    files = sorted(os.listdir(DATA_DIR))
    prefixes = [f[: -len("_features.tsv.gz")] for f in files
                if f.endswith("_features.tsv.gz") and "_raw_" not in f]

    # per donor: cell-type -> list of PIN1 log-normalised values
    per_donor = {}
    groups = {}
    composition = {}

    for pre in prefixes:
        grp = pre.split("_")[-1]
        if grp not in ("CTE", "RHI", "Control"):
            continue
        with gzip.open(os.path.join(DATA_DIR, f"{pre}_barcodes.tsv.gz"), "rt") as fh:
            n_cells = sum(1 for _ in fh)
        cells = load_cells(pre, DATA_DIR)
        if "PIN1" not in cells:
            print(f"  skip {pre}: no PIN1 counts", file=sys.stderr)
            continue

        # build a dense marker matrix (n_cells x n_markers), sparse fill
        marker_genes = [g for g in GENE_ROW if g != "PIN1"]
        M = np.zeros((n_cells, len(marker_genes)), dtype=np.float64)
        for j, g in enumerate(marker_genes):
            if g in cells:
                idx, val = cells[g]
                M[idx, j] = val

        # library size per nucleus across the marker panel + PIN1
        pin_idx, pin_val = cells["PIN1"]
        lib = M.sum(axis=1)
        lib[pin_idx] += pin_val
        lib[lib == 0] = 1.0
        Mn = np.log1p(M / lib[:, np.newaxis] * 1e4)
        pin_norm = np.zeros(n_cells)
        pin_norm[pin_idx] = np.log1p(pin_val / lib[pin_idx] * 1e4)

        # cell-type score = mean of that type's marker values
        scores = np.zeros((n_cells, len(CELL_TYPES)), dtype=np.float64)
        for k, (ct, genes) in enumerate(CELL_TYPES.items()):
            js = [marker_genes.index(g) for g in genes if g in marker_genes]
            if js:
                scores[:, k] = Mn[:, js].mean(axis=1)

        ct_names = list(CELL_TYPES.keys())
        best = scores.argmax(axis=1)
        best_val = scores.max(axis=1)
        # confidence: the winning type must beat the runner-up
        srt = np.sort(scores, axis=1)
        margin = srt[:, -1] - srt[:, -2]
        confident = (best_val > 0) & (margin > 0.05)

        per_donor[pre] = {}
        groups[pre] = grp
        composition[pre] = {}
        for k, ct in enumerate(ct_names):
            m = confident & (best == k)
            composition[pre][ct] = int(m.sum())
            vals = pin_norm[m]
            if len(vals) >= MIN_NUCLEI_PER_DONOR:
                per_donor[pre][ct] = vals
            else:
                per_donor[pre][ct] = None
        print(f"  {pre} ({grp}): " + ", ".join(
            f"{ct}={composition[pre][ct]}" for ct in ct_names), file=sys.stderr)

    # ---- per cell type: donor-level PIN1 mean, CTE vs Control ----
    results = {}
    for ct in CELL_TYPES:
        cte_vals, ctl_vals = [], []
        for pre, d in per_donor.items():
            v = d.get(ct)
            if v is None:
                continue
            mean_v = float(np.mean(v))
            if groups[pre] == "CTE":
                cte_vals.append(mean_v)
            elif groups[pre] == "Control":
                ctl_vals.append(mean_v)
        entry = {"n_CTE_donors": len(cte_vals), "n_Control_donors": len(ctl_vals)}
        if len(cte_vals) >= 3 and len(ctl_vals) >= 3:
            a = np.asarray(cte_vals)
            b = np.asarray(ctl_vals)
            diff = a.mean() - b.mean()
            se = sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))
            t = diff / se if se > 0 else float("nan")
            p = 2 * norm_sf(abs(t)) if np.isfinite(t) else float("nan")
            rng = np.random.default_rng(SEED)
            pooled = np.concatenate([a, b])
            na = len(a)
            null = np.empty(N_PERM)
            for k2 in range(N_PERM):
                perm = rng.permutation(pooled)
                null[k2] = perm[:na].mean() - perm[na:].mean()
            perm_p = float((np.abs(null) >= abs(diff)).mean())
            entry.update({
                "pin1_diff_log2": float(diff),
                "welch_p": float(p),
                "permutation_p": perm_p,
                "ci95_welch": [float(diff - 1.96 * se), float(diff + 1.96 * se)],
                "mean_CTE": float(a.mean()),
                "mean_Control": float(b.mean()),
            })
        else:
            entry["note"] = "too few donors with enough nuclei in this cell type"
        results[ct] = entry

    # ---- composition per group ----
    comp_by_group = {}
    for g in ("CTE", "RHI", "Control"):
        pres = [p for p in composition if groups[p] == g]
        if not pres:
            continue
        tot = {ct: 0 for ct in CELL_TYPES}
        grand = 0
        for p in pres:
            for ct in CELL_TYPES:
                tot[ct] += composition[p][ct]
                grand += composition[p][ct]
        comp_by_group[g] = {
            "n_donors": len(pres),
            "fractions": {ct: (tot[ct] / grand if grand else None) for ct in CELL_TYPES},
            "total_confident_nuclei": grand,
        }

    out = {
        "dataset": "GSE261807",
        "analysis": "cell-type-resolved PIN1, donor-level, marker-rule assignment",
        "n_donors": len(per_donor),
        "min_nuclei_per_donor": MIN_NUCLEI_PER_DONOR,
        "per_cell_type": results,
        "composition_by_group": comp_by_group,
        "method_note": "Nuclei assigned by nearest marker-panel score with a 0.05 margin requirement; PIN1 measured as log1p(CP4x10k) within each nucleus, then averaged per donor per cell type. Donor is the unit of replication.",
        "honesty_limitations": [
            "Marker-rule assignment is cruder than clustering; ambiguous nuclei are dropped, which can bias cell-type means if the ambiguity is group-dependent.",
            "Library size is computed over the marker panel plus PIN1 only, not the whole transcriptome, so normalisation is approximate.",
            "GSE261807 has no donor age field, so this remains unadjusted for age.",
            "Not medical advice, no clinical implication.",
        ],
        "medical_advice": False,
        "created_at": "2026-12-03",
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print()
    print(f"{'cell type':18} {'nCTE':>5} {'nCTL':>5} {'diff':>8} {'p':>8} {'perm_p':>8}")
    for ct, e in results.items():
        if "pin1_diff_log2" in e:
            print(f"{ct:18} {e['n_CTE_donors']:>5} {e['n_Control_donors']:>5} "
                  f"{e['pin1_diff_log2']:>+8.3f} {e['welch_p']:>8.4f} {e['permutation_p']:>8.4f}")
        else:
            print(f"{ct:18} {e['n_CTE_donors']:>5} {e['n_Control_donors']:>5}   (too few)")
    print()
    print("composition (fraction of confident nuclei):")
    for g, c in comp_by_group.items():
        fr = ", ".join(f"{k}={v:.3f}" for k, v in c["fractions"].items() if v is not None)
        print(f"  {g:8} n={c['n_donors']:2} {fr}")
    print(f"wrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
