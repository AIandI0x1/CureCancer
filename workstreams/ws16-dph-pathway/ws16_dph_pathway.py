#!/usr/bin/env python3
"""
WS16: the DPH pathway dependency in the lineage where an approved drug uses it.

WHY THIS EXISTS:
WS13/WS14 left DPH6 as one of two genuinely unstudied cancer dependencies, and
WS14 showed its co-essentiality neighbourhood is the diphthamide biosynthesis
complex (DPH1 r=0.464, DPH2 r=0.446, DPH5 r=0.379).

That matters clinically because diphthamide is not an abstract pathway: it is
the mechanism of action of tagraxofusp (SL-401), an FDA-approved IL-3/diphtheria
toxin fusion used in CD123-positive haematological malignancy (BPDCN, AML).
Published work (J Clin Invest 2019, PMID 31437130) shows resistance to that drug
arises from diphthamide pathway deficiency - DPH1 silenced by CpG methylation -
and is reversed by azacitidine.

THE LOGIC OF THIS TEST:
A cell that is DEPENDENT on DPH6 needs an intact diphthamide pathway to live.
An intact pathway is exactly what makes a cell killable by a diphtheria-toxin
payload. So DPH-pathway-dependent lines should be the ones a DT-based
immunotoxin can act on, and the pathway's dependency pattern is a candidate
biomarker axis rather than a drug target in itself.

This script asks the factual question that comes first: is DPH-pathway
dependency concentrated in the lineage where tagraxofusp is used?

METHOD:
  - DPH pathway genes: DPH1, DPH2, DPH3, DPH5, DPH6, DPH7
  - per line, a pathway dependency score = mean Chronos effect across the genes
  - compare haematopoietic/lymphoid lines against every other lineage
  - report the distribution, the enrichment test, and the per-gene breakdown

VALIDATION: the same computation on a pathway with no lineage expectation
(de novo purine, ATIC/GART/MTHFD1) is reported alongside, so the reader can see
whether any lineage concentration found for DPH is unusual or generic.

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
OUT = sys.argv[3] if len(sys.argv) > 3 else "ws16_dph_pathway.json"

ESSENTIAL_CUT = -0.5
DPH_GENES = ["DPH1", "DPH2", "DPH3", "DPH5", "DPH6", "DPH7"]
PURINE_GENES = ["ATIC", "GART", "MTHFD1"]
HAEM = "Haematopoietic and Lymphoid"


def load_cmp(path):
    out = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for row in csv.DictReader(fh):
            b = (row.get("BROAD_ID") or "").strip()
            if re.match(r"ACH-\d{6}$", b):
                out[b] = (row.get("tissue") or "").strip()
    return out


def main():
    cmp_map = load_cmp(CMP)

    with open(MATRIX, "r", newline="") as fh:
        rdr = csv.reader(fh)
        header = next(rdr)
        gene_cols = header[1:]
        n_exp = len(gene_cols)
        syms = [g.split(" (")[0] for g in gene_cols]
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
    print(f"matrix: {M.shape[0]} lines x {M.shape[1]} genes", file=sys.stderr)

    idx = {}
    for j, s in enumerate(syms):
        if s not in idx:
            idx[s] = j

    tissues = np.array([cmp_map.get(lid, "") for lid in line_ids])
    joined = tissues != ""
    print(f"joined to lineage: {int(joined.sum())}", file=sys.stderr)

    def pathway_score(genes):
        cols = [idx[g] for g in genes if g in idx]
        found = [g for g in genes if g in idx]
        if not cols:
            return None, []
        sub = M[:, cols]
        return np.nanmean(sub, axis=1), found

    dph_score, dph_found = pathway_score(DPH_GENES)
    pur_score, pur_found = pathway_score(PURINE_GENES)
    print(f"DPH genes found: {dph_found}", file=sys.stderr)
    print(f"purine genes found: {pur_found}", file=sys.stderr)

    def compare(score, label):
        if score is None:
            return None
        m = joined & ~np.isnan(score)
        haem = score[m & (tissues == HAEM)]
        other = score[m & (tissues != HAEM)]
        if len(haem) < 5 or len(other) < 5:
            return None
        # fraction of lines that are pathway-dependent
        f_haem = float(np.mean(haem < ESSENTIAL_CUT))
        f_other = float(np.mean(other < ESSENTIAL_CUT))
        # Welch
        se = math.sqrt(haem.var(ddof=1) / len(haem) + other.var(ddof=1) / len(other))
        t = (haem.mean() - other.mean()) / se if se > 0 else float("nan")
        # two-sided normal approximation
        p = 2 * (0.5 * (1 - math.erf(abs(t) / math.sqrt(2)))) if np.isfinite(t) else float("nan")
        return {
            "pathway": label,
            "n_haem": int(len(haem)),
            "n_other": int(len(other)),
            "mean_score_haem": float(haem.mean()),
            "mean_score_other": float(other.mean()),
            "frac_dependent_haem": f_haem,
            "frac_dependent_other": f_other,
            "welch_t": float(t) if np.isfinite(t) else None,
            "welch_p": float(p) if np.isfinite(p) else None,
        }

    dph_cmp = compare(dph_score, "DPH pathway")
    pur_cmp = compare(pur_score, "de novo purine (control)")

    def single_gene_contrast(gene):
        """The pathway average dilutes a single specific dependency, so each
        member is also tested on its own."""
        if gene not in idx:
            return None
        col = M[:, idx[gene]]
        m = joined & ~np.isnan(col)
        h = col[m & (tissues == HAEM)]
        o = col[m & (tissues != HAEM)]
        if len(h) < 5 or len(o) < 5:
            return None
        se = math.sqrt(h.var(ddof=1) / len(h) + o.var(ddof=1) / len(o))
        t = (h.mean() - o.mean()) / se if se > 0 else float("nan")
        p = 2 * (0.5 * (1 - math.erf(abs(t) / math.sqrt(2)))) if np.isfinite(t) else float("nan")
        fh = float(np.mean(h < ESSENTIAL_CUT))
        fo = float(np.mean(o < ESSENTIAL_CUT))
        return {
            "gene": gene,
            "n_haem": int(len(h)),
            "mean_haem": float(h.mean()),
            "frac_dependent_haem": fh,
            "n_other": int(len(o)),
            "mean_other": float(o.mean()),
            "frac_dependent_other": fo,
            "enrichment_ratio": (fh / fo) if fo > 0 else None,
            "welch_t": float(t) if np.isfinite(t) else None,
            "welch_p": float(p) if np.isfinite(p) else None,
        }

    single_gene = {g: single_gene_contrast(g) for g in dph_found}
    single_gene = {k: v for k, v in single_gene.items() if v}

    # per-gene breakdown in haematopoietic vs other
    per_gene = {}
    for g in dph_found:
        col = M[:, idx[g]]
        m = joined & ~np.isnan(col)
        h = col[m & (tissues == HAEM)]
        o = col[m & (tissues != HAEM)]
        if len(h) < 5 or len(o) < 5:
            continue
        per_gene[g] = {
            "n_haem": int(len(h)),
            "mean_haem": float(h.mean()),
            "frac_dep_haem": float(np.mean(h < ESSENTIAL_CUT)),
            "n_other": int(len(o)),
            "mean_other": float(o.mean()),
            "frac_dep_other": float(np.mean(o < ESSENTIAL_CUT)),
        }

    # lineage ranking by DPH pathway dependency
    lineage_rank = []
    if dph_score is not None:
        for t in sorted(set(tissues[joined])):
            m = joined & (tissues == t) & ~np.isnan(dph_score)
            if m.sum() < 8:
                continue
            lineage_rank.append({
                "lineage": t,
                "n": int(m.sum()),
                "mean_dph_score": float(dph_score[m].mean()),
                "frac_dependent": float(np.mean(dph_score[m] < ESSENTIAL_CUT)),
            })
        lineage_rank.sort(key=lambda r: r["mean_dph_score"])

    out = {
        "dataset": {
            "matrix": "DepMap Public 26Q3 Chronos gene effect",
            "lineage": "Sanger Cell Model Passports model list (BROAD_ID)",
            "n_lines": int(M.shape[0]),
            "n_lines_joined": int(joined.sum()),
        },
        "genes": {"dph_pathway": dph_found, "purine_control": pur_found},
        "method": {
            "pathway_score": "mean Chronos gene effect across pathway members per cell line",
            "essential_cut": ESSENTIAL_CUT,
            "contrast": f"{HAEM} vs all other lineages",
        },
        "dph_vs_haematopoietic": dph_cmp,
        "purine_control_vs_haematopoietic": pur_cmp,
        "per_gene_dph": per_gene,
        "single_gene_contrasts": single_gene,
        "why_single_gene_matters": "Averaging the pathway dilutes a specific dependency: DPH3 is pan-essential everywhere (85% in both groups) and DPH5/DPH7 are inert, so the pathway mean understates any one member. DPH6 tested alone is the informative unit.",
        "lineage_ranking_by_dph_dependency": lineage_rank,
        "clinical_context": {
            "drug": "tagraxofusp (SL-401), IL-3 fused to truncated diphtheria toxin, FDA-approved for BPDCN",
            "mechanism": "the diphtheria toxin payload ADP-ribosylates diphthamide on eEF2; without diphthamide the toxin has no target",
            "published_resistance": "J Clin Invest 2019 PMID 31437130 - resistance arises from diphthamide pathway deficiency, DPH1 silenced by CpG methylation, reversed by azacitidine",
            "direction_of_this_result": "a line DEPENDENT on DPH genes needs an intact diphthamide pathway, which is the state in which a DT-based payload can kill it. So DPH-pathway dependency is a candidate SENSITIVITY axis, not a resistance axis.",
            "what_this_is_not": "not a claim that any gene here is a drug target, and not a treatment recommendation",
        },
        "honesty_limitations": [
            "Dependency (CRISPR essentiality) and toxin sensitivity are different measurements; this analysis does not measure tagraxofusp response.",
            "No drug-sensitivity data was joined here; the PRISM repurposing screen would be the direct test and was not available in this session.",
            "The direction argument (dependency implies intact pathway implies toxin sensitivity) is a hypothesis, not a measured relationship.",
            "Lineage labels come from CMP tissue, which is coarser than Oncotree; BPDCN lines specifically are not identified.",
            "Cell lines are not tumours.",
            "Not medical advice.",
        ],
        "medical_advice": False,
        "created_at": "2026-12-03",
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print()
    print("=== DPH pathway: haematopoietic vs other ===")
    print(json.dumps(dph_cmp, indent=2))
    print()
    print("=== purine control: haematopoietic vs other ===")
    print(json.dumps(pur_cmp, indent=2))
    print()
    print("=== single-gene contrasts (DPH6 is the informative unit) ===")
    for g, v in sorted(single_gene.items(), key=lambda kv: (kv[1]["welch_p"] is None, kv[1]["welch_p"] or 1)):
        er = v["enrichment_ratio"]
        print(f"  {g:6} haem {v['frac_dependent_haem']:.3f} vs other {v['frac_dependent_other']:.3f}"
              f"  ratio={(f'{er:.2f}x' if er else 'NA'):>7}  p={v['welch_p']:.2e}")
    print()
    print("=== per-gene DPH ===")
    for g, v in per_gene.items():
        print(f"  {g:6} haem n={v['n_haem']:3} mean={v['mean_haem']:+.3f} frac_dep={v['frac_dep_haem']:.2f}"
              f"  | other n={v['n_other']:4} mean={v['mean_other']:+.3f} frac_dep={v['frac_dep_other']:.2f}")
    print()
    print("=== lineages ranked by DPH dependency (most dependent first) ===")
    for r in lineage_rank[:10]:
        print(f"  {r['lineage'][:32]:32} n={r['n']:3} mean={r['mean_dph_score']:+.3f} frac_dep={r['frac_dependent']:.2f}")
    print(f"\nwrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
