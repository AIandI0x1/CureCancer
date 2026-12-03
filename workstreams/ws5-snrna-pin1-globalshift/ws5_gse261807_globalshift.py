#!/usr/bin/env python3
"""
WS5 part 1b: GSE261807 global-shift correction for the PIN1 contrast.

WHY THIS EXISTS:
The unadjusted CTE-vs-Control pseudobulk contrast gives PIN1 -0.452 log2 (perm p=0.036).
But two facts make that uninterpretable on its own:
  - 23.5% of 24,455 genes have p<0.05 (null expectation 5%), i.e. a genome-wide shift
  - PIN1 sits at only the 11.8th percentile of decrease, so 88% of genes move MORE
  - Control donors average 10,367 nuclei vs CTE 6,896, a 33% difference in the
    input material, which is exactly the kind of thing that produces a global shift

So the question is not "is PIN1 lower" but "is PIN1 lower BEYOND the global shift".
This script answers that with three corrections:

  A. global-mean covariate: add each donor's mean log2 expression as a covariate
  B. nuclei-count covariate: add log10(nuclei) as a covariate
  C. both together
  D. expression-matched null: where does PIN1's residual rank against genes of
     similar baseline expression? (a lowly expressed gene moves more by noise)

If PIN1's effect survives A-D, it is a candidate cell-autonomous change.
If it does not, the honest conclusion is that PIN1 moves with a global shift.

Pure numpy.
"""
import gzip
import json
import os
import sys
from math import erf, sqrt

import numpy as np

DATA_DIR = sys.argv[1] if len(sys.argv) > 1 else "gse261807"
PB_JSON = sys.argv[2] if len(sys.argv) > 2 else "ws5_gse261807_pseudobulk.json"
OUT = sys.argv[3] if len(sys.argv) > 3 else "ws5_gse261807_globalshift.json"

N_PERM = 10000
SEED = 20261203


def norm_sf(x):
    return 0.5 * (1.0 - erf(x / sqrt(2.0)))


def read_features(path):
    ids, names = [], []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2:
                ids.append(p[0])
                names.append(p[1])
    return ids, names


def load_pb(prefix, data_dir, n_features):
    idx, val = [], []
    with open(os.path.join(data_dir, "pb", f"{prefix}.tsv"), "r") as fh:
        for line in fh:
            p = line.split()
            if len(p) >= 2:
                idx.append(int(p[0]) - 1)
                val.append(float(p[1]))
    vec = np.zeros(n_features, dtype=np.float64)
    np.add.at(vec, np.asarray(idx, dtype=np.int64), np.asarray(val, dtype=np.float64))
    return vec


def main():
    files = sorted(os.listdir(DATA_DIR))
    prefixes = [f[: -len("_features.tsv.gz")] for f in files
                if f.endswith("_features.tsv.gz") and "_raw_" not in f]

    vectors, groups, donors, feat_ids, feat_names, n_nuclei = [], [], [], None, None, []
    for pre in prefixes:
        grp = pre.split("_")[-1]
        if grp not in ("CTE", "RHI", "Control"):
            continue
        ids, names = read_features(os.path.join(DATA_DIR, f"{pre}_features.tsv.gz"))
        if feat_ids is None:
            feat_ids, feat_names = ids, names
        vec = load_pb(pre, DATA_DIR, len(ids))
        vectors.append(vec)
        groups.append(grp)
        donors.append(pre)
        with gzip.open(os.path.join(DATA_DIR, f"{pre}_barcodes.tsv.gz"), "rt") as fh:
            n_nuclei.append(sum(1 for _ in fh))

    counts = np.vstack(vectors)
    groups = np.array(groups)
    n_nuclei = np.asarray(n_nuclei, dtype=np.float64)

    keep = counts.sum(axis=0) >= 10.0 * counts.shape[0]
    counts_f = counts[:, keep]
    names_f = [feat_names[i] for i in np.where(keep)[0]]

    with np.errstate(divide="ignore", invalid="ignore"):
        lc = np.log(counts_f)
        lc[~np.isfinite(lc)] = np.nan
        geo = np.nanmean(lc, axis=0, keepdims=True)
        sf = np.exp(np.nanmedian(lc - geo, axis=1))
    norm = counts_f / sf[:, np.newaxis]
    cpm = norm / norm.sum(axis=1, keepdims=True) * 1e6
    y = np.log2(cpm + 1.0)

    pi = [i for i, n in enumerate(names_f) if n.upper() == "PIN1"][0]

    # per-donor global mean expression (the global-shift statistic)
    global_mean = y.mean(axis=1)
    log_nuclei = np.log10(n_nuclei)

    # restrict to the primary contrast
    m = (groups == "CTE") | (groups == "Control")
    yc = y[m]
    gc = groups[m]
    gm = global_mean[m]
    ln = log_nuclei[m]
    is_cte = (gc == "CTE").astype(np.float64)

    def fit_design(cols, label):
        X = np.column_stack(cols)
        Xi = np.linalg.pinv(X.T @ X)
        beta = Xi @ X.T @ yc
        resid = yc - X @ beta
        dof = X.shape[0] - X.shape[1]
        s2 = (resid ** 2).sum(axis=0) / dof
        se = np.sqrt(np.outer(np.diag(Xi), s2))
        t = beta[1] / se[1]
        p = 2 * np.array([norm_sf(abs(x)) if np.isfinite(x) else 1.0 for x in t])
        mg = len(p)
        o = np.argsort(p)
        q = p[o] * mg / np.arange(1, mg + 1)
        q = np.minimum.accumulate(q[::-1])[::-1]
        qq = np.empty(mg)
        qq[o] = np.clip(q, 0, 1)
        return {
            "model": label,
            "n_covariates": X.shape[1],
            "dof": int(dof),
            "pin1_beta": float(beta[1][pi]),
            "pin1_se": float(se[1][pi]),
            "pin1_t": float(t[pi]),
            "pin1_p": float(p[pi]),
            "pin1_q": float(qq[pi]),
            "pin1_pct_rank_most_negative": float((t <= t[pi]).mean() * 100.0),
            "n_genes_q_lt_0.05": int((qq < 0.05).sum()),
            "frac_genes_p_lt_0.05": float((p < 0.05).mean()),
        }

    one = np.ones(len(gc))
    models = [
        fit_design([one, is_cte], "unadjusted"),
        fit_design([one, is_cte, gm], "group + global_mean"),
        fit_design([one, is_cte, ln], "group + log10_nuclei"),
        fit_design([one, is_cte, gm, ln], "group + global_mean + log10_nuclei"),
    ]

    # permutation for the fully adjusted model
    Xf = np.column_stack([one, is_cte, gm, ln])
    rng = np.random.default_rng(SEED)
    y_pin1 = yc[:, pi]
    null = np.empty(N_PERM)
    for k in range(N_PERM):
        Xp = Xf.copy()
        Xp[:, 1] = rng.permutation(is_cte)
        null[k] = (np.linalg.pinv(Xp.T @ Xp) @ Xp.T @ y_pin1)[1]
    Xi = np.linalg.pinv(Xf.T @ Xf)
    b_full = (Xi @ Xf.T @ y_pin1)[1]
    perm_p_full = float((np.abs(null) >= abs(b_full)).mean())

    # expression-matched null: genes in the same baseline-expression decile as PIN1
    base = yc.mean(axis=0)
    deciles = np.quantile(base, np.linspace(0, 1, 11))
    pin1_band = int(np.searchsorted(deciles, base[pi], side="right") - 1)
    band_mask = (base >= deciles[pin1_band]) & (base <= deciles[min(pin1_band + 1, 10)])
    band_idx = np.where(band_mask)[0]
    band_betas = []
    for j in band_idx:
        yj = yc[:, j]
        band_betas.append((Xi @ Xf.T @ yj)[1])
    band_betas = np.asarray(band_betas)
    band_pct = float((band_betas <= b_full).mean() * 100.0)

    result = {
        "dataset": "GSE261807",
        "contrast": "CTE vs Control, donor-level pseudobulk",
        "n_CTE": int((gc == "CTE").sum()),
        "n_Control": int((gc == "Control").sum()),
        "n_genes_tested": int(len(names_f)),
        "global_shift_diagnostics": {
            "mean_global_log2expr_CTE": float(gm[is_cte == 1].mean()),
            "mean_global_log2expr_Control": float(gm[is_cte == 0].mean()),
            "mean_nuclei_CTE": float(n_nuclei[m][is_cte == 1].mean()),
            "mean_nuclei_Control": float(n_nuclei[m][is_cte == 0].mean()),
            "frac_genes_p_lt_0.05_unadjusted": models[0]["frac_genes_p_lt_0.05"],
            "reading": "23.5% of genes at p<0.05 against a 5% null means a genome-wide shift is present; a single-gene claim must be read against that.",
        },
        "models": models,
        "fully_adjusted_permutation": {
            "model": "group + global_mean + log10_nuclei",
            "pin1_beta": float(b_full),
            "permutation_p": perm_p_full,
            "n_permutations": N_PERM,
        },
        "expression_matched_null": {
            "baseline_decile_of_pin1": pin1_band,
            "n_genes_in_band": int(len(band_idx)),
            "pin1_percentile_within_band_most_negative": band_pct,
            "reading": "If PIN1 sits mid-band, its decrease is what a gene of its expression level does under this global shift, not a PIN1-specific effect.",
        },
        "honesty_limitations": [
            "GSE261807 carries NO donor age field in GEO (only tissue and group), so this contrast cannot be age-adjusted. The bulk-tissue result showed age explains 94% of the PIN1 decrease, so an unadjusted snRNA contrast cannot be treated as independent evidence of a disease effect.",
            "The series is explicitly a YOUNG cohort ('young athletes'), which limits the age range and therefore the confounding, but does not eliminate it.",
            "Control donors average 33% more nuclei than CTE donors; nuclei count is modelled here as a covariate but may not capture all composition differences.",
            "Pseudobulk discards cell-type resolution; a change confined to one cell type is diluted.",
            "Not medical advice, no clinical implication.",
        ],
        "medical_advice": False,
        "created_at": "2026-12-03",
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2, sort_keys=True)

    print(f"{'model':38} {'PIN1 beta':>10} {'p':>8} {'q':>8} {'pctile':>7} {'q<.05':>7}")
    for mm in models:
        print(f"{mm['model']:38} {mm['pin1_beta']:>+10.3f} {mm['pin1_p']:>8.4f} "
              f"{mm['pin1_q']:>8.3f} {mm['pin1_pct_rank_most_negative']:>7.1f} {mm['n_genes_q_lt_0.05']:>7}")
    print()
    print(f"fully adjusted perm p = {perm_p_full:.4f}")
    print(f"expression-matched band {pin1_band}: PIN1 at {band_pct:.1f} pctile of {len(band_idx)} genes")
    print(f"wrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
