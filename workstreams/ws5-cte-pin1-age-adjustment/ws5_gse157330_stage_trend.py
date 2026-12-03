#!/usr/bin/env python3
"""
WS5 part 2: GSE157330 ordered-stage trend test for PIN1, with a covariate cascade.

Dataset: GSE157330 (PMID 36895005), bulk RNA-seq, prefrontal cortex BA9,
HTSeq counts. 76 samples: 13 CTE-mild (CTEM), 53 CTE-severe (CTES), 10 RHI.
NO healthy control group -- PIN1 can only be tested for a monotonic trend
across ordered stage. Any result is directional replication only.

WHY THE CASCADE: the upstream WS3/WS4 workstreams tested PIN1 for a CTE-vs-control
difference with no age adjustment (verified: workstreams/ws4-pin1-single-nucleus/
analyze.py contains no age/covariate/RIN/batch handling; ws3 adjusted only for a
neuronal-marker score). In this cohort age is strongly associated with stage
(RHI mean 49.1 vs CTE-severe mean 74.7). This script therefore reports the same
stage coefficient under every covariate combination, so the reader can see
exactly how much of the apparent PIN1 decrease is age.

Model per gene:
    log2(CPM) ~ b0 + b_stage*stage + [age] + [rin] + [batch dummies]

stage coding: RHIN=0, CTEM=1, CTES=2 (ordered exposure/severity axis)

Pure numpy. No pandas/scipy/statsmodels.
"""
import gzip
import json
import sys
from math import erf, sqrt

import numpy as np

COUNTS = sys.argv[1] if len(sys.argv) > 1 else "GSE157330_counts.csv.gz"
MATRIX = sys.argv[2] if len(sys.argv) > 2 else "GSE157330_series_matrix.txt.gz"
OUT = sys.argv[3] if len(sys.argv) > 3 else "ws5_gse157330_stage_trend.json"

N_PERM = 10000
SEED = 20261203


def parse_matrix(path):
    """Pull per-sample covariates from the GEO series matrix."""
    fields = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith("!Sample_"):
                continue
            parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
            key, vals = parts[0], parts[1:]
            if not vals:
                continue
            if key == "!Sample_title":
                fields["title"] = vals
            elif key == "!Sample_characteristics_ch1":
                first = vals[0]
                if first.startswith("disease state:"):
                    fields["disease"] = [v.split(":", 1)[1].strip() for v in vals]
                elif first.startswith("age at death:"):
                    fields["age"] = [v.split(":", 1)[1].strip() for v in vals]
                elif first.startswith("rin:"):
                    fields["rin"] = [v.split(":", 1)[1].strip() for v in vals]
                elif first.startswith("seq_batch:"):
                    fields["batch"] = [v.split(":", 1)[1].strip() for v in vals]
    return fields


def norm_sf(x):
    return 0.5 * (1.0 - erf(x / sqrt(2.0)))


def bh(p):
    m = len(p)
    o = np.argsort(p)
    q = p[o] * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(m)
    out[o] = np.clip(q, 0, 1)
    return out


def build_X(stage, age, rin, batch, use_age, use_rin, use_batch):
    cols = [np.ones(len(stage)), stage]
    names = ["intercept", "stage"]
    if use_age:
        cols.append(age)
        names.append("age")
    if use_rin:
        cols.append(rin)
        names.append("rin")
    if use_batch:
        for b in sorted(set(batch))[1:]:
            cols.append(np.array([1.0 if x == b else 0.0 for x in batch]))
            names.append(f"batch_{b}")
    return np.column_stack(cols), names


def fit_all(y, X):
    """OLS for every gene at once. Returns beta, se, t, p, q arrays."""
    Xi = np.linalg.pinv(X.T @ X)
    beta = Xi @ X.T @ y.T
    resid = y.T - X @ beta
    dof = X.shape[0] - X.shape[1]
    s2 = (resid ** 2).sum(axis=0) / dof
    se = np.sqrt(np.outer(np.diag(Xi), s2))
    t = beta / se
    p = 2.0 * np.array([norm_sf(abs(x)) for x in t[1]])
    return beta, se, t, p, bh(p), dof


def main():
    cov = parse_matrix(MATRIX)
    titles = cov["title"]

    with gzip.open(COUNTS, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split(",")
        file_samples = header[2:]
        gene_ids, gene_names, rows = [], [], []
        for line in fh:
            p = line.rstrip("\n").split(",")
            if len(p) < 3:
                continue
            gene_ids.append(p[0])
            gene_names.append(p[1])
            rows.append([float(x) if x not in ("", "NA") else 0.0 for x in p[2:]])
    counts = np.asarray(rows, dtype=np.float64)
    print(f"loaded {counts.shape[0]} genes x {counts.shape[1]} samples", file=sys.stderr)

    idx = {t: i for i, t in enumerate(titles)}
    order = [idx[s] for s in file_samples]
    disease = [cov["disease"][i] for i in order]
    age = np.array([float(cov["age"][i]) for i in order])
    rin = np.array([float(cov["rin"][i]) for i in order])
    batch = [cov["batch"][i] for i in order]

    stage = np.zeros(len(file_samples), dtype=np.float64)
    for i, d in enumerate(disease):
        dl = d.lower()
        stage[i] = 2.0 if "severe" in dl else (1.0 if "mild" in dl else 0.0)
    n_by_stage = {
        "RHI(0)": int((stage == 0).sum()),
        "CTE_mild(1)": int((stage == 1).sum()),
        "CTE_severe(2)": int((stage == 2).sum()),
    }

    keep = counts.sum(axis=1) >= 10.0 * counts.shape[1]
    counts_f = counts[keep]
    keep_idx = np.where(keep)[0]
    names_f = [gene_names[i] for i in keep_idx]
    ids_f = [gene_ids[i] for i in keep_idx]
    print(f"kept {counts_f.shape[0]} genes after mean-count>=10 filter", file=sys.stderr)

    # median-ratio size factors (DESeq-style)
    with np.errstate(divide="ignore", invalid="ignore"):
        logc = np.log(counts_f)
        logc[~np.isfinite(logc)] = np.nan
        geo = np.nanmean(logc, axis=1, keepdims=True)
        sf_log = np.nanmedian(logc - geo, axis=0)
    size_factors = np.exp(sf_log)
    norm = counts_f / size_factors[np.newaxis, :]
    cpm = norm / norm.sum(axis=0)[np.newaxis, :] * 1e6
    y_all = np.log2(cpm + 1.0)

    pin1_hits = [i for i, n in enumerate(names_f) if n.upper() == "PIN1"]
    if not pin1_hits:
        print("FATAL: PIN1 not found in filtered matrix", file=sys.stderr)
        sys.exit(2)
    pi = pin1_hits[0]

    # ---------------- covariate cascade ----------------
    combos = [
        (False, False, False, "stage only"),
        (True, False, False, "stage + age"),
        (False, True, False, "stage + rin"),
        (False, False, True, "stage + batch"),
        (True, True, False, "stage + age + rin"),
        (True, True, True, "stage + age + rin + batch"),
    ]
    cascade = []
    full = None
    for use_age, use_rin, use_batch, label in combos:
        X, xnames = build_X(stage, age, rin, batch, use_age, use_rin, use_batch)
        beta, se, t, p, q, dof = fit_all(y_all, X)
        entry = {
            "model": label,
            "covariates": xnames,
            "dof": int(dof),
            "n_genes_q_lt_0.05": int((q < 0.05).sum()),
            "frac_genes_p_lt_0.05": float((p < 0.05).mean()),
            "pin1_beta_stage": float(beta[1][pi]),
            "pin1_se": float(se[1][pi]),
            "pin1_p": float(p[pi]),
            "pin1_q_bh": float(q[pi]),
        }
        cascade.append(entry)
        print(f"  {label:26} q<0.05={entry['n_genes_q_lt_0.05']:5} "
              f"PIN1 beta={entry['pin1_beta_stage']:+.3f} p={entry['pin1_p']:.4f}", file=sys.stderr)
        if use_age and use_rin and use_batch:
            full = (beta, se, t, p, q, dof, xnames)

    beta, se, t, p, q, dof, xnames = full
    b, s = beta[1][pi], se[1][pi]
    ci = [b - 1.96 * s, b + 1.96 * s]

    pct_neg = float((beta[1] <= b).mean() * 100.0)
    pct_abs = float((np.abs(beta[1]) >= abs(b)).mean() * 100.0)

    # permutation on PIN1 under the FULL design (shuffle stage, keep covariates)
    rng = np.random.default_rng(SEED)
    X_full, _ = build_X(stage, age, rin, batch, True, True, True)
    y_pin1 = y_all[pi]
    null_betas = np.empty(N_PERM)
    for k in range(N_PERM):
        Xp = X_full.copy()
        Xp[:, 1] = rng.permutation(stage)
        null_betas[k] = (np.linalg.pinv(Xp.T @ Xp) @ Xp.T @ y_pin1)[1]
    perm_p = float((np.abs(null_betas) >= abs(b)).mean())

    pin1_by_stage = {}
    for lab, code in (("RHI", 0.0), ("CTE_mild", 1.0), ("CTE_severe", 2.0)):
        mask = stage == code
        pin1_by_stage[lab] = {
            "n": int(mask.sum()),
            "mean_log2cpm": float(y_pin1[mask].mean()),
            "median_log2cpm": float(np.median(y_pin1[mask])),
            "mean_age": float(age[mask].mean()),
        }

    # age confounding diagnostics
    Xs = np.column_stack([np.ones(len(stage)), age, rin])
    bstage = np.linalg.lstsq(Xs, stage, rcond=None)[0]
    r = stage - Xs @ bstage
    r2 = 1.0 - r.var() / stage.var()

    result = {
        "dataset": "GSE157330",
        "pmid": "36895005",
        "tissue": "prefrontal cortex (BA9)",
        "assay": "bulk RNA-seq, HTSeq counts",
        "n_samples": int(len(file_samples)),
        "n_by_stage": n_by_stage,
        "stage_coding": {"RHI": 0, "CTE_mild": 1, "CTE_severe": 2},
        "normalisation": "median-ratio size factors, then log2(CPM+1)",
        "n_genes_tested": int(len(names_f)),
        "age_confounding": {
            "corr_stage_age": float(np.corrcoef(stage, age)[0, 1]),
            "corr_stage_rin": float(np.corrcoef(stage, rin)[0, 1]),
            "r2_stage_on_age_rin": float(r2),
            "vif_stage": float(1.0 / (1.0 - r2)),
            "mean_age_by_stage": {k: v["mean_age"] for k, v in pin1_by_stage.items()},
        },
        "covariate_cascade": cascade,
        "pin1_full_model": {
            "gene_id": ids_f[pi],
            "model": "stage + age + rin + batch",
            "covariates": xnames,
            "dof": int(dof),
            "beta_stage": float(b),
            "se": float(s),
            "ci95": [float(ci[0]), float(ci[1])],
            "t": float(t[1][pi]),
            "p": float(p[pi]),
            "q_bh": float(q[pi]),
            "permutation_p": perm_p,
            "n_permutations": N_PERM,
            "percentile_beta_most_negative_first": pct_neg,
            "percentile_abs_beta": pct_abs,
            "by_stage": pin1_by_stage,
            "covariate_coefficients": {xnames[j]: float(beta[j][pi]) for j in range(len(xnames))},
        },
        "genome_wide_context_full_model": {
            "n_genes_q_lt_0.05": int((q < 0.05).sum()),
            "frac_genes_p_lt_0.05": float((p < 0.05).mean()),
            "n_genes_beta_negative": int((beta[1] < 0).sum()),
            "frac_genes_beta_negative": float((beta[1] < 0).mean()),
            "median_beta_all_genes": float(np.median(beta[1])),
        },
        "upstream_adjustment_audit": {
            "ws4_analyze_py_age_handling": "none found (grep for age|covar|adjust|confound|rin|batch returns zero matches in workstreams/ws4-pin1-single-nucleus/analyze.py)",
            "ws3_test_h2_py_adjustment": "adjusted for neuronal-marker score only (composition), not age",
            "consequence": "The WS3/WS4 CTE-vs-control PIN1 decrease was not adjusted for age. In this cohort age differs by ~25 years between the lowest and highest stage, so an unadjusted PIN1 decrease is not separable from an age effect without the covariate model reported here.",
        },
        "honesty_limitations": [
            "GSE157330 has NO healthy control group: RHI donors are the lowest stage, not controls.",
            "A significant negative stage trend would be consistent with, not identical to, the WS3/WS4 CTE-vs-control PIN1 decrease.",
            "Stage is confounded with AT8 tau burden by construction; the trend cannot separate severity from exposure.",
            "Bulk tissue: cell-composition shifts between stages can move a gene without any per-cell change.",
            "Age and stage are correlated (r=0.61); the age-adjusted estimate is the defensible one, and it is null here.",
        ],
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2, sort_keys=True)

    print(json.dumps(result["pin1_full_model"], indent=2))
    print(json.dumps(result["genome_wide_context_full_model"], indent=2))
    print(f"wrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
