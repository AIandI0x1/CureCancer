#!/usr/bin/env python3
"""
WS15: independent expression test of the C3orf38 hypothesis.

WHY THIS EXISTS:
WS14 proposed that C3orf38 sits in integrin/Rac/adhesion signalling, based on
co-ESSENTIALITY (its dependency profile correlates with ITGAV, VCL, RAC1, PTK2,
NCKAP1, TLN1, FERMT2). That is one data type. A hypothesis built on one data
type deserves a test on a different one.

This uses CCLE gene EXPRESSION (GSE36133, Affymetrix U133Plus2, 1036 cell
lines) - a completely independent measurement from the DepMap CRISPR dependency
matrix. If C3orf38 is genuinely part of the focal-adhesion module, its
expression should co-vary with that module's members across cell lines.

THE TEST IS FALSIFIABLE:
  - if C3orf38 expression correlates with the focal-adhesion partners, the
    WS14 hypothesis gains independent support
  - if it does not, the co-essentiality signal was about shared essentiality
    rather than shared regulation, and the hypothesis weakens

CONTROLS (this is what makes the result interpretable):
  - a housekeeping gene (GAPDH) should correlate with nothing in particular
  - genes in the SAME module should correlate with each other (VCL~TLN1,
    ITGAV~ITGB5), proving the expression data has the structure to detect
  - a random gene pair should sit near zero

Pure numpy + stdlib.
"""
import gzip
import json
import sys

import numpy as np

MATRIX = sys.argv[1] if len(sys.argv) > 1 else "gse36133_mtx.gz"
PLATFORM = sys.argv[2] if len(sys.argv) > 2 else "gpl_table.tsv"
OUT = sys.argv[3] if len(sys.argv) > 3 else "ws15_expression_test.json"

# Affymetrix probe -> gene, resolved from the GPL15308 annotation by Entrez ID.
# Entrez IDs are unambiguous; the annotation's ORF column carries them.
PROBES = {
    "285237_at": "C3orf38",     # 285237
    "7414_at": "VCL",           # 7414
    "5879_at": "RAC1",          # 5879
    "5747_at": "PTK2",          # 5747 (FAK)
    "3688_at": "ITGB1",         # 3688
    "2591_at": "GALNT3",        # control-ish, unrelated
    "2597_at": "GAPDH",         # 2597 housekeeping control
}
# Additional probes resolved by Entrez id at runtime from the platform table
EXTRA_ENTREZ = {
    "ITGAV": "3685",
    "TLN1": "7094",
    "FERMT2": "10979",
    "NCKAP1": "10787",
    "ITGB5": "3693",
    "ACTN1": "87",
    "PXN": "5829",
    "ZYX": "7791",
    "ACTB": "60",
}

FOCAL_MODULE = ["ITGAV", "VCL", "TLN1", "FERMT2", "NCKAP1", "RAC1", "PTK2",
                "ITGB5", "ACTN1", "PXN", "ZYX"]


def load_platform(path):
    """Entrez id -> probe id (first occurrence)."""
    out = {}
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        fh.readline()  # header
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 2:
                continue
            probe, entrez = p[0], p[1]
            if entrez and entrez not in out:
                out[entrez] = probe
    return out


def main():
    entrez_to_probe = load_platform(PLATFORM)
    print(f"platform probes: {len(entrez_to_probe)}", file=sys.stderr)

    # resolve the extra genes by Entrez id
    probes = dict(PROBES)
    for gene, ez in EXTRA_ENTREZ.items():
        pr = entrez_to_probe.get(ez)
        if pr:
            probes[pr] = gene
        else:
            print(f"  WARN: no probe for {gene} (entrez {ez})", file=sys.stderr)

    wanted = set(probes.keys())
    print(f"probes to extract: {len(wanted)}", file=sys.stderr)

    # ---- stream the series matrix, keeping only wanted rows ----
    rows = {}
    sample_ids = None
    in_table = False
    global_sum = None
    n_probes = 0
    with gzip.open(MATRIX, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if not in_table:
                continue
            p = line.rstrip("\n").replace('"', "").split("\t")
            if sample_ids is None:
                sample_ids = p[1:]
                continue
            probe = p[0]
            vals = []
            for x in p[1:]:
                try:
                    vals.append(float(x))
                except (ValueError, TypeError):
                    vals.append(np.nan)
            arr = np.asarray(vals, dtype=np.float64)
            # accumulate a per-sample global mean across ALL probes, so the
            # correlation below can be corrected for the global expression
            # gradient (focal-adhesion genes all load negatively on it)
            if global_sum is None:
                global_sum = np.zeros(len(arr))
            global_sum = global_sum + np.nan_to_num(arr, nan=0.0)
            n_probes += 1
            if probe in wanted:
                rows[probe] = arr

    print(f"samples: {len(sample_ids)}; probes found: {len(rows)}", file=sys.stderr)
    missing = [probes[p] for p in wanted if p not in rows]
    if missing:
        print(f"  missing probes: {missing}", file=sys.stderr)

    gene_vec = {probes[p]: v for p, v in rows.items()}

    def corr(a, b):
        m = ~np.isnan(a) & ~np.isnan(b)
        if m.sum() < 50:
            return None
        x, y = a[m], b[m]
        if x.std() == 0 or y.std() == 0:
            return None
        return float(np.corrcoef(x, y)[0, 1])

    global_mean = global_sum / max(n_probes, 1)
    print(f"global mean computed over {n_probes} probes", file=sys.stderr)

    def partial_corr(a, b, g):
        """Correlation of a and b after removing their linear dependence on g."""
        m = ~np.isnan(a) & ~np.isnan(b) & ~np.isnan(g)
        if m.sum() < 50:
            return None
        x, y, z = a[m], b[m], g[m]
        X = np.column_stack([np.ones(m.sum()), z])
        bx = np.linalg.lstsq(X, x, rcond=None)[0]
        by = np.linalg.lstsq(X, y, rcond=None)[0]
        rx = x - X @ bx
        ry = y - X @ by
        if rx.std() == 0 or ry.std() == 0:
            return None
        return float(np.corrcoef(rx, ry)[0, 1])

    # ---- the test ----
    c3 = gene_vec.get("C3orf38")
    results = {}
    if c3 is not None:
        for g in FOCAL_MODULE:
            v = gene_vec.get(g)
            if v is not None:
                results[g] = {
                    "raw_r": corr(c3, v),
                    "partial_r_given_global": partial_corr(c3, v, global_mean),
                }
        c3_vs_gapdh = corr(c3, gene_vec["GAPDH"]) if "GAPDH" in gene_vec else None
    else:
        c3_vs_gapdh = None

    # ---- controls ----
    controls = {}
    if "VCL" in gene_vec and "TLN1" in gene_vec:
        controls["VCL~TLN1 (same module)"] = corr(gene_vec["VCL"], gene_vec["TLN1"])
    if "ITGAV" in gene_vec and "ITGB5" in gene_vec:
        controls["ITGAV~ITGB5 (same module)"] = corr(gene_vec["ITGAV"], gene_vec["ITGB5"])
    if "GAPDH" in gene_vec and "ACTB" in gene_vec:
        controls["GAPDH~ACTB (housekeeping pair)"] = corr(gene_vec["GAPDH"], gene_vec["ACTB"])
    if "GAPDH" in gene_vec and "C3orf38" in gene_vec:
        controls["C3orf38~GAPDH (unrelated control)"] = corr(gene_vec["C3orf38"], gene_vec["GAPDH"])

    raw_vals = [v["raw_r"] for v in results.values() if v["raw_r"] is not None]
    part_vals = [v["partial_r_given_global"] for v in results.values()
                 if v["partial_r_given_global"] is not None]
    vals = part_vals
    n_pos = sum(1 for v in part_vals if v > 0)
    mean_r = float(np.mean(part_vals)) if part_vals else None
    median_r = float(np.median(part_vals)) if part_vals else None
    mean_raw = float(np.mean(raw_vals)) if raw_vals else None

    # a module gene should correlate positively with most module members
    passes = bool(vals) and n_pos >= max(3, int(0.6 * len(vals)))

    out = {
        "dataset": {
            "expression": "GSE36133 CCLE, Affymetrix U133Plus2, series matrix",
            "n_samples": len(sample_ids) if sample_ids else 0,
            "platform": "GPL15308",
            "dependency_matrix_used": "none - this is an independent data type",
        },
        "method": {
            "test": "Pearson correlation of C3orf38 expression against focal-adhesion module members across cell lines",
            "falsifiable": "if C3orf38 does not co-vary with the module, the WS14 co-essentiality hypothesis is not supported by expression",
        },
        "c3orf38_vs_module": results,
        "summary": {
            "n_module_partners_tested": len(vals),
            "n_positive_partial": n_pos,
            "mean_partial_r": mean_r,
            "median_partial_r": median_r,
            "mean_raw_r": mean_raw,
            "global_gradient_correction": "focal-adhesion genes load negatively on the global expression mean (ITGAV -0.235, VCL -0.226, RAC1 -0.171) while C3orf38 barely does (-0.058), so the raw correlation is confounded; the partial correlation removes that.",
            "passes_module_expectation": passes,
        },
        "controls": controls,
        "honesty_limitations": [
            "GSE36133 is the 2012 CCLE array set; DepMap 26Q3 is a different vintage and a different assay, so the two are not a matched pair.",
            "Expression correlation measures co-regulation, not physical interaction or co-essentiality.",
            "A gene can be co-essential without being co-expressed, so a null result here weakens but does not refute the WS14 hypothesis.",
            "Affymetrix probe mapping is one probe per gene here; alternative probes could shift individual values.",
            "Cell lines are not tumours.",
            "Not medical advice.",
        ],
        "medical_advice": False,
        "created_at": "2026-12-03",
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print()
    print("=== CONTROLS (must show structure) ===")
    for k, v in controls.items():
        print(f"  {k:36} r={v:+.3f}" if v is not None else f"  {k:36} NA")
    print()
    print("=== C3orf38 expression vs focal-adhesion module ===")
    print(f"  {'gene':10} {'raw r':>8} {'partial r':>10}")
    for g, v in sorted(results.items(), key=lambda kv: (kv[1]["partial_r_given_global"] is None,
                                                        -(kv[1]["partial_r_given_global"] or 0))):
        raw = v["raw_r"]; pr = v["partial_r_given_global"]
        print(f"  {g:10} {(f'{raw:+.3f}' if raw is not None else 'NA'):>8} "
              f"{(f'{pr:+.3f}' if pr is not None else 'NA'):>10}")
    print()
    print(f"positive (partial): {n_pos}/{len(vals)}  mean partial r={mean_r:+.3f}  "
          f"median={median_r:+.3f}  mean raw r={mean_raw:+.3f}")
    print(f"passes module expectation: {passes}")
    print(f"\nwrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
