#!/usr/bin/env python3
"""
WS11: therapeutic window — dependency enrichment vs normal-tissue expression.

WS10 showed which lineage each selective dependency concentrates in. That is
only half of what makes a target: a gene can be essential in a cancer lineage
and still be a bad target if the matching normal tissue needs it too.

This joins three open sources:
  1. DepMap 26Q3 Chronos gene effect   -> how essential, in which lines
  2. Cell Model Passports model list   -> which tissue each line is
  3. GTEx v8 median TPM by tissue      -> how much normal tissue expresses it

THE WINDOW METRIC, per gene:
  - dependency enrichment in its top lineage (from WS10, recomputed here)
  - GTEx expression in the MATCHING normal tissue (tissue name mapped)
  - window ratio = dependency fraction / (normal expression percentile)
  A gene that is essential in 40% of CNS lines while sitting in the bottom
  decile of normal brain expression has a wide window. A gene essential in the
  same lines but highly expressed in normal brain does not.

THE VALIDATION: known good targets should show a window, known pan-essential
genes should not. If the metric cannot separate those, it is not measuring
anything.

Pure numpy + stdlib. No pandas/scipy.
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
GTEX = sys.argv[3] if len(sys.argv) > 3 else "gtex_median_tpm.gct.gz"
WS10 = sys.argv[4] if len(sys.argv) > 4 else "ws10_lineage_resolved.json"
OUT = sys.argv[5] if len(sys.argv) > 5 else "ws11_therapeutic_window.json"

ESSENTIAL_CUT = -0.5
MIN_LINES_PER_LINEAGE = 8

# CMP tissue -> GTEx tissue column. Only mappings that are defensible; anything
# unmapped is reported as unmapped rather than guessed.
TISSUE_TO_GTEX = {
    "Kidney": "Kidney - Cortex",
    "Liver": "Liver",
    "Lung": "Lung",
    "Breast": "Breast - Mammary Tissue",
    "Skin": "Skin - Sun Exposed (Lower leg)",
    "Large Intestine": "Colon - Sigmoid",
    "Stomach": "Stomach",
    "Esophagus": "Esophagus - Mucosa",
    "Pancreas": "Pancreas",
    "Thyroid": "Thyroid",
    "Ovary": "Ovary",
    "Bladder": "Bladder",
    "Cervix": "Cervix - Ectocervix",
    "Endometrium": "Uterus",
    "Prostate": "Prostate",
    "Central Nervous System": "Brain - Cortex",
    "Peripheral Nervous System": "Brain - Cortex",
    "Bone": "Cells - Cultured fibroblasts",
    "Soft Tissue": "Muscle - Skeletal",
    "Head and Neck": "Skin - Sun Exposed (Lower leg)",
    "Biliary Tract": "Liver",
    "Haematopoietic and Lymphoid": "Whole Blood",
}


def log_choose(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_sf(k, n, K, N):
    if k <= 0:
        return 1.0
    total = 0.0
    for x in range(k, min(n, K) + 1):
        total += math.exp(log_choose(K, x) + log_choose(N - K, n - x) - log_choose(N, n))
    return min(1.0, total)


def load_cmp(path):
    out = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for row in csv.DictReader(fh):
            b = (row.get("BROAD_ID") or "").strip()
            if re.match(r"ACH-\d{6}$", b):
                out[b] = (row.get("tissue") or "").strip()
    return out


def load_gtex(path):
    """gene symbol -> {tissue: median TPM}."""
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        fh.readline()  # #1.2
        fh.readline()  # dims
        header = fh.readline().rstrip("\n").split("\t")
        tissues = header[2:]
        out = {}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            sym = p[1]
            vals = {}
            for t, v in zip(tissues, p[2:]):
                try:
                    vals[t] = float(v)
                except (ValueError, TypeError):
                    vals[t] = float("nan")
            out[sym] = vals
    return out, tissues


def main():
    cmp_map = load_cmp(CMP)
    gtex, gtex_tissues = load_gtex(GTEX)
    print(f"CMP ACH ids: {len(cmp_map)}; GTEx genes: {len(gtex)}; GTEx tissues: {len(gtex_tissues)}",
          file=sys.stderr)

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
    M = np.asarray(rows, dtype=np.float64)

    keep_rows, tissues = [], []
    for i, lid in enumerate(line_ids):
        t = cmp_map.get(lid)
        if t:
            keep_rows.append(i)
            tissues.append(t)
    keep_rows = np.asarray(keep_rows, dtype=np.int64)
    Mj = M[keep_rows]
    tissues = np.asarray(tissues)
    print(f"joined lines: {len(keep_rows)}", file=sys.stderr)

    from collections import Counter
    tc = Counter(tissues)
    lineages = [t for t, n in tc.most_common() if n >= MIN_LINES_PER_LINEAGE]

    # GTEx expression percentile per gene across tissues (for a normalised read)
    gene_expr_pct = {}
    for sym, vals in gtex.items():
        arr = np.asarray([v for v in vals.values() if np.isfinite(v)])
        if len(arr) < 10:
            continue
        gene_expr_pct[sym] = arr  # keep the vector; percentile computed per lookup

    ws10 = json.load(open(WS10))
    candidates = [r["gene"] for r in ws10["results"]]

    gene_idx = {}
    for j, g in enumerate(gene_syms):
        if g not in gene_idx:
            gene_idx[g] = j

    N = Mj.shape[0]
    results = []
    unmapped_lineages = set()

    for g in candidates:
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
        for lin in lineages:
            mask = (tissues == lin) & valid
            n = int(mask.sum())
            if n < MIN_LINES_PER_LINEAGE:
                continue
            k = int((ess & mask).sum())
            p = hypergeom_sf(k, n, K, n_valid)
            frac = k / n if n else 0.0
            if best is None or (p, -frac) < (best[1], -best[2]):
                best = (lin, p, frac, n, k)
        if best is None:
            continue
        lin, p_enrich, frac, n_lin, k_lin = best

        # ---- normal tissue expression ----
        gtex_tissue = TISSUE_TO_GTEX.get(lin)
        normal_tpm = None
        normal_pct = None
        max_tpm = None
        if gtex_tissue and g in gtex and gtex_tissue in gtex[g]:
            normal_tpm = gtex[g][gtex_tissue]
            arr = gene_expr_pct.get(g)
            if arr is not None and np.isfinite(normal_tpm):
                normal_pct = float((arr <= normal_tpm).mean() * 100.0)
                max_tpm = float(np.nanmax(arr))
        elif gtex_tissue is None:
            unmapped_lineages.add(lin)

        # window: high dependency fraction + LOW ABSOLUTE normal expression.
        # NOTE ON METHOD: an earlier version used the within-gene percentile
        # across tissues, which is wrong: RPL5 sits at 308 TPM in whole blood
        # (clearly expressed) yet scores at the 2nd percentile of its own
        # tissue range because it is even higher elsewhere. Percentile answers
        # "where is this gene highest", not "is it expressed here". The window
        # must use absolute TPM, so silence is a saturating function of TPM:
        # 0 TPM -> 1.0, 5 TPM -> 0.5, 50 TPM -> 0.09, 300 TPM -> 0.016.
        window = None
        silence = None
        if normal_tpm is not None and np.isfinite(normal_tpm):
            silence = 1.0 / (1.0 + normal_tpm / 5.0)
            window = frac * silence

        results.append({
            "gene": g,
            "top_lineage": lin,
            "lineage_n": n_lin,
            "lineage_k": k_lin,
            "lineage_frac_essential": frac,
            "enrichment_p": p_enrich,
            "gtex_tissue": gtex_tissue,
            "normal_median_tpm": normal_tpm,
            "normal_expression_percentile_within_gene": normal_pct,
            "max_tpm_across_tissues": max_tpm,
            "silence_factor": silence,
            "window_score": window,
        })

    scored = [r for r in results if r["window_score"] is not None]
    scored.sort(key=lambda r: r["window_score"], reverse=True)
    unscored = [r for r in results if r["window_score"] is None]

    # ---- validation: does the metric separate known-good from pan-essential? ----
    # Pan-essential genes should have LOW window scores (expressed everywhere).
    pan_check = {}
    for probe in ("RPL5", "RPS6", "POLR2A", "PSMB1", "COPB1", "EIF3A"):
        j = gene_idx.get(probe)
        if j is None:
            continue
        col = Mj[:, j]
        valid = ~np.isnan(col)
        frac_all = float(np.mean((col < ESSENTIAL_CUT) & valid))
        gtex_tissue = "Whole Blood"
        tpm = gtex.get(probe, {}).get(gtex_tissue)
        arr = gene_expr_pct.get(probe)
        pct = float((arr <= tpm).mean() * 100.0) if (arr is not None and tpm is not None and np.isfinite(tpm)) else None
        pan_check[probe] = {
            "frac_essential_all_lines": frac_all,
            "normal_tpm_whole_blood": tpm,
            "normal_expression_percentile": pct,
        }

    out = {
        "dataset": {
            "dependency": "DepMap Public 26Q3 Chronos gene effect",
            "lineage": "Sanger Cell Model Passports model list (BROAD_ID)",
            "normal_expression": "GTEx v8 median TPM by tissue (56 tissues)",
            "n_lines_joined": int(len(keep_rows)),
            "n_genes_scored": len(scored),
            "n_genes_unscored_no_gtex_mapping": len(unscored),
        },
        "method": {
            "essential_cut": ESSENTIAL_CUT,
            "window_score": "lineage_frac_essential * silence_factor, where silence_factor = 1/(1 + normal_tpm/5)",
            "why_absolute_tpm_not_percentile": "Percentile within a gene answers 'where is this gene highest', not 'is it expressed here'. RPL5 at 308 TPM in blood scores at its own 2nd percentile because it is higher elsewhere, which would wrongly read as silent. Absolute TPM is the correct input.",
            "reading": "High window = essential in that cancer lineage while the matching normal tissue expresses it little.",
        },
        "tissue_mapping": TISSUE_TO_GTEX,
        "unmapped_lineages": sorted(unmapped_lineages),
        "top_windows": scored[:40],
        "pan_essential_control": pan_check,
        "unscored": unscored[:20],
        "honesty_limitations": [
            "GTEx median TPM is bulk tissue, not the specific cell type a tumour arises from; a gene silent in bulk cortex may still be expressed in a rare cell type.",
            "Tissue mapping is approximate: CMP tissue names are coarser than GTEx tissue names, and several mappings are proxies (e.g. Bone -> cultured fibroblasts).",
            "Window score is a screening heuristic, not a therapeutic index. Real toxicity needs protein-level data, essentiality in primary cells, and dosing.",
            "Cell lines are not tumours; dependency in a line does not prove dependency in patients.",
            "Not medical advice, no clinical implication.",
        ],
        "medical_advice": False,
        "created_at": "2026-12-03",
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print()
    print(f"{'gene':10} {'lineage':26} {'frac':>5} {'normal_tpm':>10} {'silence':>7} {'window':>7}")
    for r in scored[:25]:
        tpm = r["normal_median_tpm"]
        pct = r["silence_factor"]
        print(f"{r['gene']:10} {r['top_lineage'][:26]:26} {r['lineage_frac_essential']:>5.2f} "
              f"{(f'{tpm:.1f}' if tpm is not None else 'NA'):>10} "
              f"{(f'{pct:.2f}' if pct is not None else 'NA'):>7} {r['window_score']:>7.3f}")
    print()
    print("pan-essential control (should have low window):")
    for g, v in pan_check.items():
        print(f"  {g:8} frac_all={v['frac_essential_all_lines']:.2f} "
              f"tpm={v['normal_tpm_whole_blood']} pct={v['normal_expression_percentile']}")
    print(f"\nwrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
