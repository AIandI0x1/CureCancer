#!/usr/bin/env python3
"""T11210 step A: genome-wide pseudobulk per donor x cell type for GSE261807.

Reads the CellRanger-filtered 10x matrices extracted from GSE261807_RAW.tar directly
(no intermediate per-nucleus tables needed).

Cell-type assignment reproduces WS4 (third_party/curecancer/workstreams/ws4-pin1-single-nucleus/analyze.py):
  QC lib_size >= 1000 and n_genes >= 400;
  per-nucleus marker score = mean log1p(count / lib_size * 1e4) over the WS4 marker panel
  (a marker symbol is used only if it occurs exactly once in features.tsv, as in WS4);
  z-score each cell-type score across ALL QC nuclei of the dataset (ddof=1, as pandas);
  assign top type if top z >= 1.0 and top z - runner-up z >= 0.5, else Unassigned.
Then every gene's counts are summed over the nuclei of each (donor, cell type).
Pure numpy. Output: one .npz per donor plus assignment_summary.json in OUT_DIR.

usage: ws5_t11210_celltype_pseudobulk.py <dir with *_matrix.mtx.gz, *_features.tsv.gz, *_barcodes.tsv.gz> <out_dir>
"""
import gzip, io, os, sys, json, time
import numpy as np

DATA = sys.argv[1]
OUT = sys.argv[2]
os.makedirs(OUT, exist_ok=True)

MARKERS = {
    "Excitatory": ["SLC17A7", "SLC17A6", "SATB2", "CAMK2A"],
    "Inhibitory": ["GAD1", "GAD2", "SLC6A1"],
    "Astrocyte":  ["AQP4", "SLC1A2", "ALDH1L1", "GFAP"],
    "Microglia":  ["CSF1R", "P2RY12", "DOCK8", "APBB1IP"],
    "Oligodendrocyte": ["MBP", "PLP1", "MOBP", "MOG"],
}
TYPES = list(MARKERS)
MIN_LIB, MIN_GENES = 1000, 400
Z_MIN, Z_GAP = 1.0, 0.5

prefixes = sorted(f[:-len("_matrix.mtx.gz")] for f in os.listdir(DATA)
                  if f.endswith("_matrix.mtx.gz") and "_raw_" not in f)
print(f"[A] {len(prefixes)} donor matrices", flush=True)

# ---- pass 1: per-nucleus library size, genes detected, marker counts ----
loaded = {}
features_ref = None
marker_rows = None
for pre in prefixes:
    t0 = time.time()
    with gzip.open(os.path.join(DATA, pre + "_features.tsv.gz"), "rt") as fh:
        feats = [l.rstrip("\n").split("\t") for l in fh]
    if features_ref is None:
        features_ref = feats
        syms = [f[1] if len(f) > 1 else "" for f in feats]
        marker_rows = {}
        for t in TYPES:
            for g in MARKERS[t]:
                idx = [i for i, s in enumerate(syms) if s == g]
                if len(idx) == 1:
                    marker_rows[g] = idx[0]
                else:
                    print(f"[A] marker {g}: {len(idx)} feature rows, skipped (WS4 rule)", flush=True)
    elif [f[0] for f in feats] != [f[0] for f in features_ref]:
        raise SystemExit(f"feature order differs in {pre}")
    with gzip.open(os.path.join(DATA, pre + "_barcodes.tsv.gz"), "rt") as fh:
        ncells = sum(1 for _ in fh)
    with gzip.open(os.path.join(DATA, pre + "_matrix.mtx.gz"), "rb") as fh:
        raw = fh.read()
    arr = np.loadtxt(io.BytesIO(raw), dtype=np.int64, comments="%")
    g = arr[:, 0] - 1
    c = arr[:, 1] - 1
    v = arr[:, 2]
    lib = np.bincount(c, weights=v, minlength=ncells).astype(float)
    ng = np.bincount(c, minlength=ncells).astype(float)
    mk = {}
    for gene, row in marker_rows.items():
        m = g == row
        mk[gene] = np.bincount(c[m], weights=v[m], minlength=ncells).astype(float)
    loaded[pre] = (g, c, v, lib, ng, mk, ncells)
    print(f"  loaded {pre}: {ncells} nuclei, nnz={len(v)} ({time.time()-t0:.1f}s)", flush=True)

scores = {}
allS = []
for pre in prefixes:
    g, c, v, lib, ng, mk, ncells = loaded[pre]
    qc = (lib >= MIN_LIB) & (ng >= MIN_GENES)
    safe_lib = np.where(lib > 0, lib, 1.0)
    S = np.zeros((ncells, len(TYPES)))
    for k, t in enumerate(TYPES):
        vals = [np.log1p(mk[gene] / safe_lib * 1e4) for gene in MARKERS[t] if gene in mk]
        S[:, k] = np.mean(vals, axis=0)
    scores[pre] = (S, qc)
    allS.append(S[qc])
Sall = np.vstack(allS)
mu, sd = Sall.mean(axis=0), Sall.std(axis=0, ddof=1)

assign_summary = {}
labels = {}
for pre in prefixes:
    S, qc = scores[pre]
    Z = (S - mu) / sd
    srt = np.sort(Z, axis=1)
    ok = qc & (srt[:, -1] >= Z_MIN) & ((srt[:, -1] - srt[:, -2]) >= Z_GAP)
    lab = np.where(ok, Z.argmax(axis=1), -1)
    labels[pre] = lab
    assign_summary[pre] = {"n_nuclei": int(len(lab)), "n_qc": int(qc.sum()),
                           **{t: int((lab == k).sum()) for k, t in enumerate(TYPES)},
                           "Unassigned_qc": int(((lab == -1) & qc).sum())}
    print(f"  {pre}: " + json.dumps(assign_summary[pre]), flush=True)

# ---- pass 2: genome-wide pseudobulk ----
ngenes = len(features_ref)
for pre in prefixes:
    g, c, v, lib, ng, mk, ncells = loaded[pre]
    lab = labels[pre]
    pb = np.zeros((len(TYPES), ngenes), dtype=np.int64)
    nuc = np.zeros(len(TYPES), dtype=np.int64)
    tot_all = np.zeros(ngenes, dtype=np.int64)
    np.add.at(tot_all, g, v)
    labc = lab[c]
    for k in range(len(TYPES)):
        m = labc == k
        np.add.at(pb[k], g[m], v[m])
        nuc[k] = int((lab == k).sum())
    np.savez_compressed(os.path.join(OUT, pre + ".npz"), pb=pb, nuclei=nuc, total=tot_all,
                        types=np.array(TYPES), ens=np.array([f[0] for f in features_ref]),
                        sym=np.array([f[1] if len(f) > 1 else "" for f in features_ref]))
    print(f"  pseudobulk {pre}: nuclei_by_type={nuc.tolist()}", flush=True)

with open(os.path.join(OUT, "assignment_summary.json"), "w") as fh:
    json.dump({"assignment": "WS4 marker z-score rule", "qc": [MIN_LIB, MIN_GENES],
               "z_min": Z_MIN, "z_gap": Z_GAP, "markers": MARKERS,
               "marker_feature_rows_1based": {k: v + 1 for k, v in marker_rows.items()},
               "donors": assign_summary}, fh, indent=1, sort_keys=True)
print("[A] done", flush=True)
