#!/usr/bin/env python3
"""T11210 step B: GSE261807 cell-type pseudobulk PIN1 reanalysis with median-ratio
normalisation, expression+dispersion-matched null genes and donor-label permutation;
plus the GSE157330 ordered-stage GLM (re-run from the committed WS5 code path).

Spec: 0x1-proof-kernel/0x1/artifacts/ops/curecancer/ws_pin1_robustness.json
(reanalysis_design_spec, T10885). Pure numpy. Deterministic (fixed seeds).

usage: ws5_t11210_celltype_medianratio.py <pb_ct_dir> <gse157330_counts.csv.gz> <gse157330_series_matrix.txt.gz> <ws5_stage_trend.py> <out.json>
"""
import gzip, json, math, os, subprocess, sys, tempfile
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ws5_common import norm_sf  # shared WS5 helper
from ws5_gse157330_stage_trend import bh  # shared WS5 BH implementation

PB, C157, M157, STAGE_PY, OUT = sys.argv[1:6]
TYPES = ["Excitatory", "Inhibitory", "Astrocyte", "Microglia", "Oligodendrocyte"]
MIN_NUCLEI = 50          # WS4 threshold per donor x cell type
SEED = 20261218
N_PERM = 10000
L2E = math.log2(math.e)




def pois_glm(y, X, offset, max_iter=100, tol=1e-11):
    """Poisson log-link GLM by IRLS; returns beta, model-based covariance."""
    beta = np.zeros(X.shape[1])
    beta[0] = math.log(max(y.mean(), 1e-3)) - offset.mean()
    for _ in range(max_iter):
        eta = offset + X @ beta
        mu = np.exp(np.clip(eta, -50, 50))
        z = eta - offset + (y - mu) / mu
        XtW = X.T * mu
        H = XtW @ X
        new = np.linalg.solve(H, XtW @ z)
        done = np.max(np.abs(new - beta)) < tol
        beta = new
        if done:
            break
    eta = offset + X @ beta
    mu = np.exp(np.clip(eta, -50, 50))
    cov = np.linalg.inv((X.T * mu) @ X)
    return beta, cov, mu


def qpois(y, x, offset):
    """statsmodels-compatible quasi-Poisson: Pearson-X2 dispersion, z test."""
    X = np.column_stack([np.ones(len(y)), x])
    beta, cov, mu = pois_glm(y, X, offset)
    df = len(y) - X.shape[1]
    disp = float(np.sum((y - mu) ** 2 / mu) / df)
    se = math.sqrt(cov[1, 1] * disp)
    b = float(beta[1])
    z = b / se
    return {"log2RR": b * L2E, "se_log2": se * L2E,
            "ci95": [(b - 1.96 * se) * L2E, (b + 1.96 * se) * L2E],
            "p": 2 * norm_sf(abs(z)), "dispersion": disp}


def welch(a, b):
    d = a.mean() - b.mean()
    se = math.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))
    t = d / se
    # Welch-Satterthwaite df, t distribution via regularised incomplete beta (numeric)
    df = se ** 4 / ((a.var(ddof=1) / len(a)) ** 2 / (len(a) - 1) + (b.var(ddof=1) / len(b)) ** 2 / (len(b) - 1))
    return float(d), float(se), float(t), float(df)


def betainc_reg(a, b, x):
    """Regularised incomplete beta I_x(a,b) by continued fraction (Lentz)."""
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    lbeta = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    front = math.exp(lbeta + a * math.log(x) + b * math.log(1 - x))
    if x < (a + 1) / (a + b + 2):
        return front * cf(a, b, x) / a
    return 1 - math.exp(lbeta + b * math.log(1 - x) + a * math.log(x)) * cf(b, a, 1 - x) / b


def cf(a, b, x):
    """Continued fraction for the incomplete beta (Numerical Recipes betacf)."""
    tiny = 1e-300
    eps = 3e-14
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < tiny:
        d = tiny
    d = 1.0 / d
    h = d
    for m in range(1, 300):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < tiny:
            d = tiny
        c = 1.0 + aa / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < tiny:
            d = tiny
        c = 1.0 + aa / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def t_two_sided_p(t, df):
    x = df / (df + t * t)
    return betainc_reg(df / 2, 0.5, x)


def median_ratio_sf(counts):
    """DESeq-style median-of-ratios size factors; counts donors x genes.
    Reference = geometric mean per gene over donors with nonzero counts handled by nan (as WS5 pseudobulk)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        lc = np.log(counts.astype(float))
        lc[~np.isfinite(lc)] = np.nan
        geo = np.nanmean(lc, axis=0, keepdims=True)
        sf = np.exp(np.nanmedian(lc - geo, axis=1))
    return sf


# ---------------- load donor x cell-type pseudobulk ----------------
files = sorted(f for f in os.listdir(PB) if f.endswith(".npz"))
donors, groups, PBCT, NUC, ENS, SYM = [], [], [], [], None, None
for f in files:
    pre = f[:-4]
    z = np.load(os.path.join(PB, f))
    donors.append(pre)
    groups.append(pre.split("_")[-1])
    PBCT.append(z["pb"])
    NUC.append(z["nuclei"])
    if ENS is None:
        ENS, SYM = z["ens"], z["sym"]
PBCT = np.stack(PBCT)          # donors x types x genes
NUC = np.stack(NUC)            # donors x types
groups = np.array(groups)
pin_rows = [i for i, s in enumerate(SYM) if s == "PIN1"]
assert len(pin_rows) == 1, pin_rows
PIN1 = pin_rows[0]
print(f"[B] loaded {len(donors)} donors; groups " + json.dumps({g: int((groups == g).sum()) for g in ("CTE", "RHI", "Control")}))

results = {}
for k, ct in enumerate(TYPES):
    counts_all = PBCT[:, k, :].astype(float)
    nuc = NUC[:, k]
    ok = nuc >= MIN_NUCLEI
    # median-ratio size factors per cell type across ALL donors passing the nucleus threshold
    keep_gene = counts_all[ok].sum(axis=0) >= 10.0 * ok.sum()
    keep_gene[PIN1] = True
    sub = counts_all[ok][:, keep_gene]
    sf_sub = median_ratio_sf(sub)
    sf = np.full(len(donors), np.nan)
    sf[ok] = sf_sub
    pin_col = int(np.where(np.where(keep_gene)[0] == PIN1)[0][0])

    norm = sub / sf_sub[:, None]
    cpm = norm / norm.sum(axis=1, keepdims=True) * 1e6
    y = np.log2(cpm + 1.0)
    g_ok = groups[ok]
    m = (g_ok == "CTE") | (g_ok == "Control")
    yc = y[m]
    is_cte = (g_ok[m] == "CTE").astype(float)
    n_cte, n_ctl = int(is_cte.sum()), int((1 - is_cte).sum())
    lib = sub.sum(axis=1)[m]
    pin_counts = sub[m, pin_col]
    sfr = sf_sub[m]

    # (1) WS4 replication: quasi-Poisson with library-size offset (uncorrected for global shifts)
    q_lib = qpois(pin_counts, is_cte, np.log(lib))
    # (2) median-ratio: quasi-Poisson with size-factor offset
    q_mr = qpois(pin_counts, is_cte, np.log(sfr))
    # (3) median-ratio log2 CPM difference of donor means (Welch)
    a = yc[is_cte == 1, pin_col]
    b = yc[is_cte == 0, pin_col]
    d, se, t, df = welch(a, b)
    welch_p = t_two_sided_p(t, df)

    # genome-wide log2RR (Welch diff) and t for every gene, median-ratio normalised
    A = yc[is_cte == 1]
    B = yc[is_cte == 0]
    diff_all = A.mean(axis=0) - B.mean(axis=0)
    se_all = np.sqrt(A.var(axis=0, ddof=1) / n_cte + B.var(axis=0, ddof=1) / n_ctl)
    with np.errstate(divide="ignore", invalid="ignore"):
        t_all = np.where(se_all > 0, diff_all / se_all, 0.0)

    # (4) donor-label permutation of the median-ratio log2RR
    rng = np.random.default_rng(SEED + k)
    pooled = yc[:, pin_col]
    n = len(pooled)
    null = np.empty(N_PERM)
    for i in range(N_PERM):
        pm = rng.permutation(n)
        null[i] = pooled[pm[:n_cte]].mean() - pooled[pm[n_cte:]].mean()
    perm_p = float((np.sum(np.abs(null) >= abs(d) - 1e-12) + 1) / (N_PERM + 1))

    # (5) matched null: same baseline-expression decile as PIN1 AND dispersion within 2x of PIN1
    base = yc.mean(axis=0)
    disp = yc.std(axis=0, ddof=1)
    dec = np.quantile(base, np.linspace(0, 1, 11))
    band = int(np.clip(np.searchsorted(dec, base[pin_col], side="right") - 1, 0, 9))
    in_band = (base >= dec[band]) & (base <= dec[band + 1])
    dpin = disp[pin_col]
    matched = in_band & (disp >= dpin / 2) & (disp <= dpin * 2)
    matched[pin_col] = False
    md = diff_all[matched]
    mt = t_all[matched]
    matched_p_two = float((np.sum(np.abs(md) >= abs(d) - 1e-12) + 1) / (len(md) + 1))
    matched_p_lower = float((np.sum(md <= d + 1e-12) + 1) / (len(md) + 1))
    pct_decrease = float((md <= d).mean() * 100)
    band_only = in_band.copy()
    band_only[pin_col] = False
    band_p_two = float((np.sum(np.abs(diff_all[band_only]) >= abs(d) - 1e-12) + 1) / (band_only.sum() + 1))

    # genome-wide context under median-ratio normalisation
    p_all = np.array([t_two_sided_p(tt, n_cte + n_ctl - 2) for tt in t_all])  # approx (pooled df) for context only
    q_all = bh(p_all)

    results[ct] = {
        "n_donors_CTE": n_cte,
        "n_donors_Control": n_ctl,
        "n_donors_used_for_size_factors": int(ok.sum()),
        "donors_excluded_lt_min_nuclei": [donors[i] for i in range(len(donors)) if not ok[i]],
        "nuclei_by_donor": {donors[i]: int(nuc[i]) for i in range(len(donors))},
        "n_genes_tested": int(keep_gene.sum()),
        "size_factors_median_ratio": {donors[i]: float(sf[i]) for i in range(len(donors)) if ok[i]},
        "pin1_mean_log2cpm_CTE": float(a.mean()),
        "pin1_mean_log2cpm_Control": float(b.mean()),
        "log2RR_median_ratio_welch": d,
        "welch_se": se,
        "welch_df": df,
        "welch_p": welch_p,
        "qpois_library_offset_uncorrected": q_lib,
        "qpois_median_ratio_offset": q_mr,
        "permutation_p": perm_p,
        "n_permutations": N_PERM,
        "matched_null": {
            "rule": "genes in PIN1 baseline-expression decile (mean median-ratio log2CPM across CTE+Control donors) with across-donor SD within [0.5x, 2x] of PIN1",
            "expression_decile": band,
            "n_genes_in_expression_band": int(band_only.sum()),
            "n_genes_matched": int(matched.sum()),
            "pin1_percentile_most_decreased_first": pct_decrease,
            "p_two_sided": matched_p_two,
            "p_lower_tail": matched_p_lower,
            "p_two_sided_expression_band_only": band_p_two,
        },
        "genome_wide_context": {
            "frac_genes_welch_p_lt_0.05": float((p_all < 0.05).mean()),
            "n_genes_bh_q_lt_0.05": int((q_all < 0.05).sum()),
            "median_log2RR_all_genes": float(np.median(diff_all)),
            "pin1_percentile_most_decreased_first_all_genes": float((diff_all <= d).mean() * 100),
        },
    }
    print(f"  {ct:16s} n={n_cte}/{n_ctl} log2RR_mr={d:+.3f} welch_p={welch_p:.4f} "
          f"qpois_lib={q_lib['log2RR']:+.3f}/{q_lib['p']:.4f} qpois_mr={q_mr['log2RR']:+.3f}/{q_mr['p']:.4f} "
          f"perm_p={perm_p:.4f} matched_p={matched_p_two:.4f} (n_matched={int(matched.sum())})", flush=True)

# BH across the 5 cell types, per p-value family
for key, getter in [
    ("bh_q_welch", lambda r: r["welch_p"]),
    ("bh_q_qpois_median_ratio", lambda r: r["qpois_median_ratio_offset"]["p"]),
    ("bh_q_qpois_library_offset", lambda r: r["qpois_library_offset_uncorrected"]["p"]),
    ("bh_q_permutation", lambda r: r["permutation_p"]),
    ("bh_q_matched_null", lambda r: r["matched_null"]["p_two_sided"]),
]:
    qs = bh(np.asarray([getter(results[c]) for c in TYPES], dtype=float))
    for c, q in zip(TYPES, qs):
        results[c][key] = float(q)

# ---------------- GSE157330 stage trend, via the committed WS5 script ----------------
tmp = tempfile.mkdtemp(prefix="t11210_stage_")
st_out = os.path.join(tmp, "stage.json")
proc = subprocess.run([sys.executable, STAGE_PY, C157, M157, st_out], capture_output=True, text=True)
print(proc.stdout)
if proc.returncode != 0:
    print(proc.stderr)
    raise SystemExit("stage trend script failed")
stage = json.load(open(st_out))

out = {
    "task_id": "T11210",
    "gse261807_celltype_medianratio": results,
    "gse157330_stage_trend_rerun": stage,
}
with open(OUT, "w") as fh:
    json.dump(out, fh, indent=1, sort_keys=True)
print(f"[B] wrote {OUT}")
