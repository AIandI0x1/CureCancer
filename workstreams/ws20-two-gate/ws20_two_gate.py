#!/usr/bin/env python3
"""
WS20: the two-gate test — who could a CD123/diphtheria-toxin therapy actually reach?

WHY THIS EXISTS:
WS17 tried to test the WS16 direction claim with a small-molecule proxy (NH125) and
failed, because tagraxofusp is a biologic and PRISM covers small molecules only.
That left the question open. But the question decomposes into two gates that ARE
measurable from data already on disk:

  GATE 1 (entry):  does the cell express CD123 (IL3RA)? Without the receptor the
                   IL-3 moiety cannot deliver the payload at all.
  GATE 2 (payload): is the diphthamide pathway intact? Without diphthamide on
                   eEF2 the toxin has no substrate to ADP-ribosylate.

A cell is only reachable if BOTH gates are open. That is a conjunction, and it is
testable: CD123 from CCLE expression, diphthamide-pathway integrity from DepMap
dependency (a line DEPENDENT on DPH6 needs the pathway, i.e. it is intact).

THE JOIN: GSE36133 sample titles are cell-line names -> PRISM ccle_name -> depmap_id
-> DepMap Chronos. Verified in this script and reported with coverage.

WHAT THIS CAN AND CANNOT SAY:
  - CAN: how many lines in the panel clear both gates, and whether the two gates
    are independent (they should be, and if they are not that is itself a finding)
  - CANNOT: that a line would respond to tagraxofusp. Receptor expression is not
    surface protein, pathway dependency is not pathway activity, and neither is a
    dose-response. This narrows the candidate set; it does not predict response.

Pure numpy + stdlib.
"""
import csv
import gzip
import json
import math
import re
import sys

import numpy as np

GTEX_MTX = sys.argv[1] if len(sys.argv) > 1 else "gse36133_mtx.gz"
PLATFORM = sys.argv[2] if len(sys.argv) > 2 else "gpl_table.tsv"
PRISM_CL = sys.argv[3] if len(sys.argv) > 3 else "prism_cl.csv"
MATRIX = sys.argv[4] if len(sys.argv) > 4 else "gene_effect.csv"
OUT = sys.argv[5] if len(sys.argv) > 5 else "ws20_two_gate.json"
CMP = sys.argv[6] if len(sys.argv) > 6 else "model_list_latest.csv.gz"

ESSENTIAL_CUT = -0.5
IL3RA_PROBE = "3563_at"
DPH_GENES = ["DPH1", "DPH2", "DPH3", "DPH5", "DPH6", "DPH7"]
# CD123-high threshold: top quartile of IL3RA expression across the panel
CD123_QUANTILE = 0.75


def load_cmp_meta(path):
    """ACH id -> {tissue, cancer_type, model_name} from Cell Model Passports.

    Disease labels are read from the source rather than typed from memory: an
    earlier draft of the WS20 write-up asserted EOL-1 was "eosinophilic
    leukaemia" when CMP labels it Acute Myeloid Leukemia. Prose labels drift;
    the source does not.
    """
    out = {}
    try:
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            for row in csv.DictReader(fh):
                b = (row.get("BROAD_ID") or "").strip()
                if re.match(r"ACH-\d{6}$", b):
                    out[b] = {
                        "tissue": (row.get("tissue") or "").strip(),
                        "cancer_type": (row.get("cancer_type") or "").strip(),
                        "model_name": (row.get("model_name") or "").strip(),
                    }
    except FileNotFoundError:
        pass
    return out


def norm_ccl(name):
    """Normalise a cell-line name for matching across sources."""
    n = name.strip().upper()
    n = re.sub(r"_[A-Z0-9 _]+$", "", n)   # strip PRISM tissue suffix
    n = re.sub(r"[^A-Z0-9]", "", n)
    return n


def main():
    # ---------- 1. CD123 expression from CCLE ----------
    il3ra = None
    sample_names = None
    in_table = False
    with gzip.open(GTEX_MTX, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                sample_names = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if not in_table:
                continue
            p = line.rstrip("\n").replace('"', "").split("\t")
            if p[0] == "ID_REF":
                continue
            if p[0] == IL3RA_PROBE:
                il3ra = np.array([float(x) if x not in ("", "NA", "null") else np.nan
                                  for x in p[1:]], dtype=np.float64)
                break
    if il3ra is None or sample_names is None:
        print("FATAL: could not read IL3RA from the expression matrix", file=sys.stderr)
        sys.exit(2)
    print(f"CCLE: {len(sample_names)} samples, IL3RA probe {IL3RA_PROBE}", file=sys.stderr)

    # ---------- 2. PRISM ccle_name -> depmap_id ----------
    name_to_ach = {}
    with open(PRISM_CL, newline="", encoding="utf-8", errors="replace") as fh:
        for row in csv.DictReader(fh):
            ach = (row.get("depmap_id") or "").strip()
            ccl = (row.get("ccle_name") or "").strip()
            if ach and ccl:
                name_to_ach[norm_ccl(ccl)] = ach
    print(f"PRISM: {len(name_to_ach)} cell-line names", file=sys.stderr)

    # ---------- 3. DepMap dependency for the DPH pathway ----------
    dph_effect = {}
    with open(MATRIX, "r", newline="") as fh:
        rdr = csv.reader(fh)
        header = next(rdr)
        syms = [g.split(" (")[0] for g in header[1:]]
        cols = {syms.index(g): g for g in DPH_GENES if g in syms}
        found = list(cols.values())
        for row in rdr:
            if not row or not row[0]:
                continue
            ach = row[0].strip()
            vals = []
            for j in cols:
                try:
                    vals.append(float(row[j + 1]))
                except (ValueError, IndexError, TypeError):
                    pass
            if vals:
                dph_effect[ach] = float(np.mean(vals))
    print(f"DepMap: DPH pathway score for {len(dph_effect)} lines (genes: {found})",
          file=sys.stderr)

    # ---------- 4. join and evaluate both gates ----------
    rows = []
    unmatched = 0
    for i, name in enumerate(sample_names):
        ach = name_to_ach.get(norm_ccl(name))
        if ach is None:
            unmatched += 1
            continue
        expr = il3ra[i] if i < len(il3ra) else np.nan
        dep = dph_effect.get(ach)
        rows.append({"cell_line": name, "depmap_id": ach,
                     "il3ra_expr": None if not np.isfinite(expr) else float(expr),
                     "dph_pathway_score": dep})

    joined = [r for r in rows if r["il3ra_expr"] is not None and r["dph_pathway_score"] is not None]
    print(f"joined with both measurements: {len(joined)} (unmatched names: {unmatched})",
          file=sys.stderr)

    if len(joined) < 50:
        print("FATAL: too few joined lines to analyse", file=sys.stderr)
        sys.exit(2)

    cmp_meta = load_cmp_meta(CMP)
    for r in joined:
        meta = cmp_meta.get(r["depmap_id"], {})
        r["tissue"] = meta.get("tissue", "")
        r["cancer_type"] = meta.get("cancer_type", "")
        r["cmp_model_name"] = meta.get("model_name", "")

    expr = np.array([r["il3ra_expr"] for r in joined])
    dep = np.array([r["dph_pathway_score"] for r in joined])
    cd123_cut = float(np.quantile(expr, CD123_QUANTILE))

    for r in joined:
        r["cd123_high"] = r["il3ra_expr"] >= cd123_cut
        # pathway intact = line is dependent on the DPH genes
        r["pathway_intact"] = r["dph_pathway_score"] < ESSENTIAL_CUT
        r["both_gates_open"] = r["cd123_high"] and r["pathway_intact"]

    n = len(joined)
    n_cd123 = sum(1 for r in joined if r["cd123_high"])
    n_intact = sum(1 for r in joined if r["pathway_intact"])
    n_both = sum(1 for r in joined if r["both_gates_open"])

    # independence of the two gates: expected joint if independent
    p_cd = n_cd123 / n
    p_in = n_intact / n
    expected_both = p_cd * p_in * n
    # 2x2 chi-square (1 df) without scipy
    a = sum(1 for r in joined if r["cd123_high"] and r["pathway_intact"])
    b = sum(1 for r in joined if r["cd123_high"] and not r["pathway_intact"])
    c = sum(1 for r in joined if not r["cd123_high"] and r["pathway_intact"])
    d = sum(1 for r in joined if not r["cd123_high"] and not r["pathway_intact"])
    chi2 = 0.0
    for obs, exp in ((a, (a+b)*(a+c)/n), (b, (a+b)*(b+d)/n),
                     (c, (c+d)*(a+c)/n), (d, (c+d)*(b+d)/n)):
        if exp > 0:
            chi2 += (obs - exp) ** 2 / exp
    # p for chi2 with 1 df = erfc(sqrt(chi2/2))
    p_indep = math.erfc(math.sqrt(chi2 / 2.0))

    # ---- lineage-stratified independence ----
    # A shared lineage effect (haematopoietic lines are both CD123+ and DPH-dependent)
    # would make the gates look associated globally without any real mechanism link.
    # Re-test inside the largest tissue stratum to see whether the association survives.
    strata = {}
    for r in joined:
        if r["tissue"]:
            strata.setdefault(r["tissue"], []).append(r)
    strat_results = []
    for tissue, rows_t in sorted(strata.items(), key=lambda kv: -len(kv[1])):
        if len(rows_t) < 30:
            continue
        a2 = sum(1 for r in rows_t if r["cd123_high"] and r["pathway_intact"])
        b2 = sum(1 for r in rows_t if r["cd123_high"] and not r["pathway_intact"])
        c2 = sum(1 for r in rows_t if not r["cd123_high"] and r["pathway_intact"])
        d2 = sum(1 for r in rows_t if not r["cd123_high"] and not r["pathway_intact"])
        n2 = a2 + b2 + c2 + d2
        if n2 == 0 or (a2 + b2) == 0 or (c2 + d2) == 0:
            continue
        chi2_2 = 0.0
        for obs, exp in ((a2, (a2+b2)*(a2+c2)/n2), (b2, (a2+b2)*(b2+d2)/n2),
                         (c2, (c2+d2)*(a2+c2)/n2), (d2, (c2+d2)*(b2+d2)/n2)):
            if exp > 0:
                chi2_2 += (obs - exp) ** 2 / exp
        strat_results.append({
            "tissue": tissue, "n": n2,
            "both": a2, "cd123_only": b2, "pathway_only": c2, "neither": d2,
            "p_pathway_given_cd123_high": (a2 / (a2 + b2)) if (a2 + b2) else None,
            "p_pathway_given_cd123_low": (c2 / (c2 + d2)) if (c2 + d2) else None,
            "chi2_1df": chi2_2,
            "p": math.erfc(math.sqrt(chi2_2 / 2.0)),
        })

    out = {
        "dataset": {
            "expression": "GSE36133 CCLE, Affymetrix U133Plus2 (IL3RA probe 3563_at)",
            "dependency": "DepMap Public 26Q3 Chronos gene effect",
            "lineage_join": "PRISM Repurposing 20Q2 cell line info (ccle_name -> depmap_id)",
            "n_samples_expression": len(sample_names),
            "n_joined_both": n,
            "n_unmatched_names": unmatched,
        },
        "gates": {
            "gate1_entry_cd123": {
                "measure": "IL3RA (CD123) expression, top quartile",
                "threshold_log2_expression": cd123_cut,
                "n_high": n_cd123,
                "fraction_high": n_cd123 / n,
            },
            "gate2_payload_diphthamide": {
                "measure": "mean Chronos effect across DPH1/2/3/5/6/7 < -0.5 = pathway required",
                "n_intact": n_intact,
                "fraction_intact": n_intact / n,
            },
            "both_gates_open": {
                "n": n_both,
                "fraction": n_both / n,
                "expected_if_independent": expected_both,
            },
        },
        "independence_test": {
            "contingency": {"both": a, "cd123_only": b, "pathway_only": c, "neither": d},
            "chi2_1df": chi2,
            "p": p_indep,
            "reading": "If p is large the two gates are independent, which is what the mechanism predicts: receptor expression and pathway integrity are unrelated biology. A small p would mean the panel is confounded and the conjunction is not meaningful.",
        },
        "lineage_stratified_independence": strat_results,
        "candidates_both_gates": sorted(
            [{"cell_line": r["cell_line"], "depmap_id": r["depmap_id"],
              "tissue": r["tissue"], "cancer_type": r["cancer_type"],
              "cmp_model_name": r["cmp_model_name"],
              "il3ra_expr": r["il3ra_expr"], "dph_score": r["dph_pathway_score"]}
             for r in joined if r["both_gates_open"]],
            key=lambda r: -r["il3ra_expr"]),
        "what_this_cannot_say": [
            "Receptor mRNA expression is not surface protein. A line with high IL3RA transcript may lack CD123 on the surface.",
            "DPH-pathway dependency indicates the pathway is required, not that diphthamide is fully modified or that the toxin will ADP-ribosylate efficiently.",
            "Neither gate is a dose-response. This narrows a candidate set; it does not predict tagraxofusp sensitivity.",
            "Tagraxofusp itself is a biologic and is not in any small-molecule screen available here.",
        ],
        "honesty_limitations": [
            "GSE36133 is the 2012 CCLE array set; DepMap 26Q3 is a different vintage and assay.",
            "The top-quartile CD123 threshold is a choice, not a clinical cutoff.",
            "Cell-line name matching is normalised string matching and can miss or mis-join lines.",
            "Cell lines are not tumours.",
            "Not medical advice, no clinical implication, not a treatment recommendation.",
        ],
        "medical_advice": False,
        "created_at": "2026-12-03",
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print()
    print(f"joined lines: {n}")
    print(f"GATE 1 CD123 high:      {n_cd123:4} ({n_cd123/n*100:.1f}%)  threshold log2={cd123_cut:.2f}")
    print(f"GATE 2 pathway intact:  {n_intact:4} ({n_intact/n*100:.1f}%)")
    print(f"BOTH gates open:        {n_both:4} ({n_both/n*100:.1f}%)  expected if independent: {expected_both:.1f}")
    print(f"independence: chi2={chi2:.2f} p={p_indep:.3f}")
    print()
    print("lineage-stratified independence (does the association survive inside a tissue?):")
    for r in strat_results[:5]:
        print(f"  {r['tissue'][:28]:28} n={r['n']:3} both={r['both']:2} "
              f"P(path|cd123hi)={r['p_pathway_given_cd123_high']} p={r['p']:.3f}")
    print()
    print(f"all {len(out['candidates_both_gates'])} candidates with both gates open:")
    for r in out["candidates_both_gates"]:
        print(f"  {r['cell_line']:14} IL3RA={r['il3ra_expr']:6.2f}  DPH={r['dph_score']:+.3f}  "
              f"{r['tissue'][:26]:26} {r['cancer_type'][:34]}")
    print(f"\nwrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
