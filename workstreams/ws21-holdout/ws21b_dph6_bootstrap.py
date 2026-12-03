#!/usr/bin/env python3
"""
WS21b: does the WS16 DPH6 lineage enrichment replicate under resampling?

WHY THIS EXISTS:
WS21 showed the WS9 selectivity ranking replicates strongly overall (Spearman
+0.93 vs null max +0.07) but that DPH6 is NOT stable in the top 60: it ranks 67
in one half and 87 in the other. That is a real weakness in the WS9 evidence for
DPH6 specifically.

But DPH6's headline number never came from WS9's rank. It came from WS16: a
2.37x enrichment of DPH6 dependency in haematopoietic lines, p=5.6e-09. That is a
different statistic on a different contrast, and it has never been resampled.

This bootstraps that contrast. Resample lines with replacement 2000 times and
report the distribution of the enrichment ratio and its p-value. If the 2.37x
sits inside a tight bootstrap interval, the WS16 finding is stable. If the
interval spans 1.0, it is not.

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
OUT = sys.argv[3] if len(sys.argv) > 3 else "ws21b_dph6_bootstrap.json"

ESSENTIAL_CUT = -0.5
GENE = "DPH6"
HAEM = "Haematopoietic and Lymphoid"
N_BOOT = 2000
SEED = 20261203


def main():
    cmp_map = {}
    try:
        with gzip.open(CMP, "rt", encoding="utf-8", errors="replace") as fh:
            for row in csv.DictReader(fh):
                b = (row.get("BROAD_ID") or "").strip()
                if re.match(r"ACH-\d{6}$", b):
                    cmp_map[b] = (row.get("tissue") or "").strip()
    except FileNotFoundError:
        print("FATAL: need the CMP model list for lineage", file=sys.stderr)
        sys.exit(2)

    with open(MATRIX, "r", newline="") as fh:
        rdr = csv.reader(fh)
        header = next(rdr)
        syms = [g.split(" (")[0] for g in header[1:]]
        j = syms.index(GENE)
        ids, vals = [], []
        for row in rdr:
            if not row or not row[0]:
                continue
            try:
                v = float(row[j + 1])
            except (ValueError, IndexError, TypeError):
                continue
            t = cmp_map.get(row[0].strip(), "")
            if not t:
                continue
            ids.append(row[0].strip())
            vals.append(v)
    v = np.asarray(vals)
    is_haem = np.array([cmp_map[i] == HAEM for i in ids])
    print(f"{GENE}: {len(v)} lines with lineage, {int(is_haem.sum())} haematopoietic",
          file=sys.stderr)

    def contrast(dep_mask):
        h = v[is_haem & dep_mask]
        o = v[~is_haem & dep_mask]
        if len(h) < 5 or len(o) < 5:
            return None
        fh_ = float(np.mean(h < ESSENTIAL_CUT))
        fo_ = float(np.mean(o < ESSENTIAL_CUT))
        se = math.sqrt(h.var(ddof=1) / len(h) + o.var(ddof=1) / len(o))
        t = (h.mean() - o.mean()) / se if se > 0 else float("nan")
        p = math.erfc(abs(t) / math.sqrt(2.0)) if np.isfinite(t) else float("nan")
        return {"ratio": (fh_ / fo_) if fo_ > 0 else float("inf"),
                "fh": fh_, "fo": fo_, "t": t, "p": p,
                "n_h": int(len(h)), "n_o": int(len(o))}

    obs = contrast(np.ones(len(v), dtype=bool))
    if obs is None:
        print("FATAL: contrast not computable", file=sys.stderr)
        sys.exit(2)
    print(f"observed: ratio {obs['ratio']:.2f}x  fh {obs['fh']:.3f}  fo {obs['fo']:.3f}  "
          f"t {obs['t']:.2f}  p {obs['p']:.2e}", file=sys.stderr)

    rng = np.random.default_rng(SEED)
    n = len(v)
    ratios, ps, ts = [], [], []
    for _ in range(N_BOOT):
        idx = rng.integers(0, n, n)          # resample lines with replacement
        vb = v[idx]
        hb = is_haem[idx]
        if hb.sum() < 5 or (~hb).sum() < 5:
            continue
        h = vb[hb]
        o = vb[~hb]
        fh_ = float(np.mean(h < ESSENTIAL_CUT))
        fo_ = float(np.mean(o < ESSENTIAL_CUT))
        se = math.sqrt(h.var(ddof=1) / len(h) + o.var(ddof=1) / len(o))
        if se <= 0:
            continue
        t = (h.mean() - o.mean()) / se
        p = math.erfc(abs(t) / math.sqrt(2.0))
        ratios.append((fh_ / fo_) if fo_ > 0 else np.nan)
        ps.append(p)
        ts.append(t)
    ratios = np.asarray(ratios, dtype=float)
    ps = np.asarray(ps)
    ts = np.asarray(ts)
    ratios = ratios[np.isfinite(ratios)]

    ci_lo, ci_hi = np.percentile(ratios, [2.5, 97.5])
    frac_sig = float(np.mean(ps < 0.05))
    frac_ratio_gt1 = float(np.mean(ratios > 1.0))

    verdict = None
    if ci_lo > 1.0 and frac_sig > 0.95:
        verdict = ("STABLE: the enrichment replicates in >95% of bootstrap resamples and the "
                   "95% interval on the ratio excludes 1.0")
    elif frac_sig > 0.8:
        verdict = ("MOSTLY STABLE: significant in most resamples but the interval is wide")
    else:
        verdict = ("NOT STABLE: the enrichment does not hold up under resampling")

    out = {
        "gene": GENE,
        "contrast": f"{HAEM} vs all other lineages, fraction dependent (Chronos < {ESSENTIAL_CUT})",
        "observed": obs,
        "bootstrap": {
            "n_resamples": int(len(ratios)),
            "ratio_mean": float(ratios.mean()),
            "ratio_ci95": [float(ci_lo), float(ci_hi)],
            "t_mean": float(ts.mean()),
            "frac_resamples_p_lt_0.05": frac_sig,
            "frac_resamples_ratio_gt_1": frac_ratio_gt1,
        },
        "verdict": verdict,
        "why_this_matters": (
            "WS21 found DPH6 is not stable in the WS9 top-60 ranking (rank 67 and 87 in the two "
            "halves). Its headline evidence was never the WS9 rank, it was this WS16 enrichment. "
            "This bootstrap tests whether that specific number survives resampling."
        ),
        "honesty_limitations": [
            "Bootstrap resamples lines, so it measures sensitivity to which lines are in the panel, not to batch or assay variation.",
            "The fraction-dependent contrast is coarse; a continuous effect-size contrast could be more powerful.",
            "Lineage labels come from CMP and are coarser than Oncotree.",
            "Cell lines are not tumours.",
            "Not medical advice.",
        ],
        "medical_advice": False,
        "created_at": "2026-12-03",
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print()
    print(f"observed ratio {obs['ratio']:.2f}x  p {obs['p']:.2e}")
    print(f"bootstrap over {len(ratios)} resamples:")
    print(f"  ratio mean {ratios.mean():.2f}x  95% CI [{ci_lo:.2f}, {ci_hi:.2f}]")
    print(f"  fraction with p<0.05: {frac_sig:.3f}")
    print(f"  fraction with ratio>1: {frac_ratio_gt1:.3f}")
    print()
    print(f"VERDICT: {verdict}")
    print(f"\nwrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
