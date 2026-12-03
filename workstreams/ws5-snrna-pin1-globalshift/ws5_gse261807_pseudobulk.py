#!/usr/bin/env python3
"""
WS5 part 1: GSE261807 single-nucleus pseudobulk reanalysis of PIN1.

Dataset: GSE261807 (PMID 40963024), 10x snRNA-seq, dorsolateral frontal cortex.
28 donors: 11 CTE, 9 RHI, 8 Control. Per-donor filtered matrices (cellranger-6.0.1).

THE QUESTION THIS ANSWERS, AND WHY IT IS THE DECISIVE ONE:
WS5 part 2 (GSE157330, bulk tissue) showed the PIN1 decrease is an age effect.
But bulk tissue cannot distinguish "PIN1 is lower per cell" from "the cell-type
mix shifted". Single-nucleus data can: aggregate counts per donor, then compare
CTE vs Control across donors. A per-cell change survives pseudobulk; a pure
composition change shows up as a cell-type proportion difference instead.

INPUT: pre-aggregated per-donor pseudobulk vectors in <DATA_DIR>/pb/<prefix>.tsv
(gene_index<TAB>summed_count), produced by awk over each *_matrix.mtx.gz.
Aggregating 27M nonzeros x 28 donors in pure Python is too slow; awk does it
at C speed. See run.sh for the exact extraction command.

DESIGN:
  1. per donor, sum counts across all nuclei (pseudobulk)  [done upstream]
  2. median-ratio size factors, log2(CPM+1)
  3. PIN1 ~ group (CTE vs Control), plus a three-level view including RHI
  4. donor-level test (n=19 for CTE vs Control), so the unit of replication is
     the donor, not the nucleus -- nuclei within a donor are not independent
  5. permutation over donor labels, which is the defensible inference at n=19

Pure numpy. No pandas/scipy/statsmodels/anndata/scanpy.
"""
import gzip
import json
import os
import sys
from math import erf, sqrt

import numpy as np

DATA_DIR = sys.argv[1] if len(sys.argv) > 1 else "gse261807"
OUT = sys.argv[2] if len(sys.argv) > 2 else "ws5_gse261807_pseudobulk.json"

N_PERM = 10000
SEED = 20261203


def norm_sf(x):
    return 0.5 * (1.0 - erf(x / sqrt(2.0)))


def read_features(path):
    ids, names = [], []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 2:
                continue
            ids.append(p[0])
            names.append(p[1])
    return ids, names


def load_pseudobulk(prefix, data_dir):
    """Load a cached per-donor pseudobulk vector (1-based gene index -> count)."""
    path = os.path.join(data_dir, "pb", f"{prefix}.tsv")
    idx, val = [], []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            p = line.split()
            if len(p) < 2:
                continue
            idx.append(int(p[0]) - 1)
            val.append(float(p[1]))
    return np.asarray(idx, dtype=np.int64), np.asarray(val, dtype=np.float64)


def main():
    files = sorted(os.listdir(DATA_DIR))
    prefixes = [f[: -len("_features.tsv.gz")] for f in files
                if f.endswith("_features.tsv.gz") and "_raw_" not in f]
    print(f"found {len(prefixes)} donor matrices", file=sys.stderr)

    vectors, groups, donors, feat_ids, feat_names, n_nuclei = [], [], [], None, None, []
    for pre in prefixes:
        parts = pre.split("_")
        grp = parts[-1]
        if grp not in ("CTE", "RHI", "Control"):
            print(f"  skip unknown group: {pre}", file=sys.stderr)
            continue
        ids, names = read_features(os.path.join(DATA_DIR, f"{pre}_features.tsv.gz"))
        if feat_ids is None:
            feat_ids, feat_names = ids, names
        elif ids != feat_ids:
            print(f"  WARN feature order differs: {pre}", file=sys.stderr)
        n_features = len(ids)
        idx, val = load_pseudobulk(pre, DATA_DIR)
        vec = np.zeros(n_features, dtype=np.float64)
        np.add.at(vec, idx, val)
        vectors.append(vec)
        groups.append(grp)
        donors.append(pre)
        with gzip.open(os.path.join(DATA_DIR, f"{pre}_barcodes.tsv.gz"), "rt") as fh:
            n_nuclei.append(sum(1 for _ in fh))
        print(f"  {pre}: {n_nuclei[-1]} nuclei, {len(idx)} genes detected", file=sys.stderr)

    counts = np.vstack(vectors)          # donors x genes
    groups = np.array(groups)
    n_nuclei = np.asarray(n_nuclei, dtype=np.float64)
    print(f"pseudobulk: {counts.shape[0]} donors x {counts.shape[1]} genes", file=sys.stderr)

    keep = counts.sum(axis=0) >= 10.0 * counts.shape[0]
    counts_f = counts[:, keep]
    names_f = [feat_names[i] for i in np.where(keep)[0]]
    ids_f = [feat_ids[i] for i in np.where(keep)[0]]
    print(f"kept {counts_f.shape[1]} genes after mean-count>=10 filter", file=sys.stderr)

    # median-ratio size factors; counts_f is donors x genes, so factors are per DONOR
    with np.errstate(divide="ignore", invalid="ignore"):
        lc = np.log(counts_f)
        lc[~np.isfinite(lc)] = np.nan
        geo = np.nanmean(lc, axis=0, keepdims=True)      # per-gene geometric mean
        sf = np.exp(np.nanmedian(lc - geo, axis=1))      # per-donor size factor
    norm = counts_f / sf[:, np.newaxis]
    cpm = norm / norm.sum(axis=1, keepdims=True) * 1e6
    y = np.log2(cpm + 1.0)               # donors x genes

    pin1 = [i for i, n in enumerate(names_f) if n.upper() == "PIN1"]
    if not pin1:
        print("FATAL: PIN1 not in filtered features", file=sys.stderr)
        sys.exit(2)
    pi = pin1[0]

    results = {}

    # ---------- contrast 1: CTE vs Control (primary) ----------
    m = (groups == "CTE") | (groups == "Control")
    yc = y[m]
    gc = groups[m]
    cte = yc[gc == "CTE"][:, pi]
    ctl = yc[gc == "Control"][:, pi]
    diff = cte.mean() - ctl.mean()
    se = sqrt(cte.var(ddof=1) / len(cte) + ctl.var(ddof=1) / len(ctl))
    t = diff / se
    p = 2 * norm_sf(abs(t))

    rng = np.random.default_rng(SEED)
    pooled = np.concatenate([cte, ctl])
    n_c = len(cte)
    null = np.empty(N_PERM)
    for k in range(N_PERM):
        perm = rng.permutation(pooled)
        null[k] = perm[:n_c].mean() - perm[n_c:].mean()
    perm_p = float((np.abs(null) >= abs(diff)).mean())

    # genome-wide context for the same contrast
    a = yc[gc == "CTE"]
    b = yc[gc == "Control"]
    ma, mb = a.mean(0), b.mean(0)
    va, vb = a.var(0, ddof=1), b.var(0, ddof=1)
    seg = np.sqrt(va / a.shape[0] + vb / b.shape[0])
    with np.errstate(divide="ignore", invalid="ignore"):
        tg = (ma - mb) / seg
    pg = 2 * np.array([norm_sf(abs(x)) if np.isfinite(x) else 1.0 for x in tg])
    mg = len(pg)
    o = np.argsort(pg)
    q = pg[o] * mg / np.arange(1, mg + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    qg = np.empty(mg)
    qg[o] = np.clip(q, 0, 1)

    results["contrast_CTE_vs_Control"] = {
        "n_CTE": int(len(cte)),
        "n_Control": int(len(ctl)),
        "pin1_mean_log2cpm_CTE": float(cte.mean()),
        "pin1_mean_log2cpm_Control": float(ctl.mean()),
        "pin1_diff_log2": float(diff),
        "welch_se": float(se),
        "welch_t": float(t),
        "welch_p": float(p),
        "permutation_p": perm_p,
        "n_permutations": N_PERM,
        "ci95_welch": [float(diff - 1.96 * se), float(diff + 1.96 * se)],
        "genome_wide": {
            "n_genes_tested": int(mg),
            "n_genes_q_lt_0.05": int((qg < 0.05).sum()),
            "frac_genes_p_lt_0.05": float((pg < 0.05).mean()),
            "pin1_pct_rank_most_negative_first": float((tg <= tg[pi]).mean() * 100.0),
        },
    }

    # ---------- contrast 2: three-level view ----------
    lv = {}
    for g in ("CTE", "RHI", "Control"):
        vals = y[groups == g][:, pi]
        lv[g] = {
            "n_donors": int(len(vals)),
            "mean_log2cpm": float(vals.mean()),
            "median_log2cpm": float(np.median(vals)),
            "sd": float(vals.std(ddof=1)) if len(vals) > 1 else None,
            "mean_nuclei": float(n_nuclei[groups == g].mean()),
        }
    grand = y[:, pi].mean()
    ss_between = sum(len(y[groups == g][:, pi]) *
                     (y[groups == g][:, pi].mean() - grand) ** 2 for g in lv)
    ss_within = sum(((y[groups == g][:, pi] - y[groups == g][:, pi].mean()) ** 2).sum() for g in lv)
    df_b, df_w = 2, len(y) - 3
    F = (ss_between / df_b) / (ss_within / df_w) if ss_within > 0 else float("nan")
    results["contrast_three_level"] = {
        "by_group": lv,
        "anova_F": float(F),
        "anova_df": [df_b, df_w],
        "note": "F reported without a p-value approximation; the donor-level permutation above is the primary inference.",
    }

    # ---------- composition check ----------
    pin1_all = y[:, pi]
    r_nuclei = float(np.corrcoef(pin1_all, n_nuclei)[0, 1]) if len(pin1_all) > 2 else None
    results["composition_check"] = {
        "corr_pin1_vs_nuclei_per_donor": r_nuclei,
        "nuclei_by_group": {g: {"mean": float(n_nuclei[groups == g].mean()),
                                "min": float(n_nuclei[groups == g].min()),
                                "max": float(n_nuclei[groups == g].max())} for g in lv},
        "interpretation": "Pseudobulk sums all nuclei per donor, so a per-cell PIN1 change survives this test while a pure cell-type-mix change would show as a group difference in nuclei counts or in marker genes, not as a per-cell PIN1 shift.",
    }

    results["dataset"] = {
        "accession": "GSE261807",
        "pmid": "40963024",
        "assay": "10x snRNA-seq, cellranger-6.0.1, dorsolateral frontal cortex",
        "n_donors": int(len(y)),
        "groups": {g: int((groups == g).sum()) for g in ("CTE", "RHI", "Control")},
        "unit_of_replication": "donor (nuclei within a donor are not independent)",
        "normalisation": "pseudobulk per donor, median-ratio size factors, log2(CPM+1)",
        "donor_ids": donors,
    }
    results["honesty_limitations"] = [
        "Pseudobulk per donor discards cell-type resolution: a change confined to one cell type is diluted by the others.",
        "No age covariate is included in this contrast; the bulk-tissue result already showed age dominates a PIN1 difference, so an unadjusted snRNA contrast must be read with that in mind.",
        "n=19 donors for the primary contrast is small; the permutation p is the defensible inference, not the Welch p.",
        "This is not medical advice and carries no clinical implication.",
    ]
    results["medical_advice"] = False
    results["created_at"] = "2026-12-03"

    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2, sort_keys=True)

    print(json.dumps(results["contrast_CTE_vs_Control"], indent=2))
    print(json.dumps(results["contrast_three_level"]["by_group"], indent=2))
    print(f"wrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
