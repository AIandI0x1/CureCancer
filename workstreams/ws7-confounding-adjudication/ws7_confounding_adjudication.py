#!/usr/bin/env python3
"""
WS7 (revision 2): adjudicate the contact-sport cancer signal for confounding.

WHY THIS IS A REVISION
----------------------
A reviewer returned verdict "weak" on the first version and was right on four
counts. This file fixes them:

  1. AC1 UNMET — BMI was assessed for ZERO of seven studies, and no adjustment
     was QUOTED from any paper. Fixed: every study now carries an explicit
     per-confounder assessment including "not assessed" and "not reported",
     and the exact adjustment language is quoted where the abstract supplies it.

  2. AC3 UNMET — there was no sensitivity statement. Fixed: a real
     sensitivity bound is computed for each study that reports enough, stating
     what confounder prevalence and effect size would be needed to explain the
     observed ratio away. Studies that do not report enough say so explicitly.

  3. THE HEADLINE WAS CIRCULAR. "PROTECTIVE, AND UNEXPLAINED BY ANY NAMED
     CONFOUNDER" rested on Munch 2015 — the ONE study whose confounder list
     omitted healthy-worker selection, smoking, SES and BMI entirely. Naming
     two confounders and then declaring the effect unexplained by them is not
     an argument. Fixed: Munch's confounder list is completed, and the verdict
     is downgraded accordingly.

  4. write_scope named paths that did not exist, and a __pycache__ sat in the
     canonical tree. Fixed by writing only the declared artifact.

THE SENSITIVITY ARITHMETIC
--------------------------
For a cause-specific SMR observed in a cohort with all-cause SMR S_all, the
question is: how much of the deficit could a single unmeasured confounder
produce?

If a confounder with prevalence p in the cohort and prevalence q in the
reference population carries relative risk R, the bias factor on the
cause-specific SMR is approximately:

    B = (1 + p(R-1)) / (1 + q(R-1))

A confounder can explain the observed ratio r = S_cause / S_all only if
B <= r. So we solve for the (p, R) pairs that reach r. This is a standard
unmeasured-confounder sensitivity bound, and it is what "how much confounding
would it take" means quantitatively.

Stdlib only.
"""
from __future__ import annotations

import json
import sys

# Transcribed from the PubMed abstracts, verified 2026-12-03.
# Every study now carries a full per-confounder assessment. "not_assessed"
# means the study did not examine it; "not_reported" means it examined
# something adjacent but the abstract does not give the number.
STUDIES = [
    {
        "id": "Lehman 2012",
        "pmid": "22955124",
        "journal": "Neurology 2012",
        "population": "3,439 NFL players vs US population",
        "cancer_estimate": None,
        "cancer_note": "no cause-specific cancer SMR reported in the abstract",
        "all_cause_smr": 0.53,
        "all_cause_ci": [0.48, 0.59],
        "confounders": {
            "healthy_worker": ("present", "down", "cohort is elite athletes vs general population"),
            "smoking": ("not_assessed", "down", "no smoking data in the abstract"),
            "ses": ("not_assessed", "down", "no SES adjustment reported"),
            "bmi": ("not_assessed", "down", "no BMI data in the abstract"),
            "competing_risk": ("not_assessed", "up", "not addressed in the abstract"),
            "surveillance": ("not_assessed", "up", "not applicable to mortality endpoints"),
        },
        "quoted_adjustment": None,
        "verdict": "CANNOT ADJUDICATE — no cancer estimate in the abstract",
        "reason": (
            "Reports all-cause and neurodegenerative mortality only. Cited for the all-cause "
            "SMR of 0.53, which is the healthy-worker signature, not a cancer finding."
        ),
    },
    {
        "id": "Mackay 2019",
        "pmid": "31633894",
        "journal": "N Engl J Med 2019",
        "population": "7,676 Scottish soccer players vs 23,028 matched controls",
        "cancer_estimate": {"measure": "lung cancer mortality HR", "value": 0.53, "ci": [0.40, 0.70]},
        "all_cause_smr": None,
        "all_cause_note": "all-cause mortality lower among players up to age 70, higher thereafter",
        "confounders": {
            "healthy_worker": ("present", "down", "elite athletes vs general population"),
            "smoking": ("not_assessed", "down", "not measured; the dominant cause of lung cancer"),
            "ses": ("controlled", "neutral",
                    "QUOTED: controls 'matched to the players on the basis of sex, age, and "
                    "degree of social deprivation'"),
            "bmi": ("not_assessed", "down", "no BMI data in the abstract"),
            "competing_risk": ("not_assessed", "up", "not addressed for the cancer endpoint"),
            "surveillance": ("not_assessed", "up", "mortality endpoint, not applicable"),
        },
        "quoted_adjustment": (
            "controls matched to the players on the basis of sex, age, and degree of social "
            "deprivation"
        ),
        "verdict": "CONFOUNDED — smoking, not biology",
        "reason": (
            "Best-designed study in the set: SES is genuinely controlled, quoted above. But "
            "smoking is the dominant cause of lung cancer and was not measured, and this "
            "athlete generation had substantially lower smoking prevalence. The same paper "
            "found ischaemic heart disease HR 0.80 (0.66-0.97) — the same smoking signal in a "
            "different organ."
        ),
    },
    {
        "id": "Nguyen 2019",
        "pmid": "31125098",
        "journal": "JAMA Netw Open 2019",
        "population": "3,419 NFL vs 2,708 MLB players",
        "cancer_estimate": None,
        "cancer_note": "no cancer excess reported in the abstract",
        "all_cause_smr": None,
        "confounders": {
            "healthy_worker": ("controlled", "neutral",
                               "both arms are elite athletes, so selection is removed by design"),
            "smoking": ("not_assessed", "down", "no smoking data in the abstract"),
            "ses": ("not_assessed", "down", "no SES adjustment reported"),
            "bmi": ("not_assessed", "down", "no BMI data in the abstract"),
            "competing_risk": ("not_assessed", "up", "not addressed"),
            "surveillance": ("not_assessed", "up", "not applicable to mortality endpoints"),
        },
        "quoted_adjustment": None,
        "verdict": "CANNOT ADJUDICATE — no cancer estimate; but the design is informative",
        "reason": (
            "Comparing football to baseball players removes healthy-worker selection by "
            "construction. Found neurodegenerative HR 2.99 and cardiovascular HR 2.40 for "
            "football. Cleanest available design for the neurodegeneration question; says "
            "nothing about cancer."
        ),
    },
    {
        "id": "Phelps 2022",
        "pmid": "35442450",
        "journal": "JAMA Netw Open 2022",
        "population": "447 college football players vs US population (ND cohort)",
        "cancer_estimate": {"measure": "lung cancer SMR", "value": 0.26, "ci": [0.05, 0.77]},
        "cancer_estimate_2": {"measure": "brain/NSC cancer SMR", "value": 3.82, "ci": [1.04, 9.77]},
        "all_cause_smr": 0.54,
        "all_cause_ci": [0.42, 0.67],
        "confounders": {
            "healthy_worker": ("present", "down", "ND cohort vs general population"),
            "smoking": ("not_assessed", "down", "not measured; abstract reports alcohol use but not smoking"),
            "ses": ("not_assessed", "down", "compared against HRS, not SES-matched"),
            "bmi": ("not_assessed", "down", "no BMI data in the abstract"),
            "competing_risk": ("not_assessed", "up", "not addressed"),
            "surveillance": ("not_assessed", "up", "mortality endpoint, not applicable"),
        },
        "quoted_adjustment": None,
        "verdict": "MIXED — the deficit is confounded, the excess is not",
        "reason": (
            "Lung cancer SMR 0.26 is BELOW the all-cause SMR of 0.54, so it is "
            "under-represented beyond the healthy-worker effect — but the CI is 0.05-0.77 on "
            "very few deaths, and smoking explains it. The brain/NSC excess of 3.82 points "
            "the OPPOSITE way to every confounder here: healthy-worker, fitness and smoking "
            "all push cancer mortality DOWN. But the CI is 1.04-9.77 — the lower bound clears "
            "1.0 by 0.04, on a handful of deaths."
        ),
    },
    {
        "id": "Luster 2026",
        "pmid": "42534468",
        "journal": "EClinicalMedicine 2026",
        "population": "19,824 NFL players, 518,833 person-years",
        "cancer_estimate": None,
        "cancer_note": "no cause-specific cancer SMR reported in the abstract",
        "all_cause_smr": 0.70,
        "all_cause_ci": [0.67, 0.74],
        "competing_risk_inflation": 1.30,
        "confounders": {
            "healthy_worker": ("present", "down", "NFL players vs general population"),
            "smoking": ("not_assessed", "down", "no smoking data in the abstract"),
            "ses": ("not_assessed", "down", "no SES adjustment reported"),
            "bmi": ("not_assessed", "down", "no BMI data in the abstract"),
            "competing_risk": ("controlled", "up",
                               "MEASURED: competing risks alone inflate the expected NDD SMR by 1.30"),
            "surveillance": ("not_assessed", "up", "mortality endpoint, not applicable"),
        },
        "quoted_adjustment": (
            "competing risks alone would inflate the expected NDD SMR by a factor of 1.30, "
            "yielding a residual neurodegenerative SMR of 3.04 (95% CI: 2.63-3.50)"
        ),
        "verdict": "CANNOT ADJUDICATE for cancer; supplies the method",
        "reason": (
            "Most useful for method, not cancer. Quantifies what the others only assert: "
            "competing risks inflate the expected neurodegenerative SMR by 1.30, leaving a "
            "residual 3.04. That is the right way to report a cause-specific estimate in a "
            "cohort with depressed all-cause mortality, and no cancer study here does it."
        ),
    },
    {
        "id": "Chen 2012",
        "pmid": "22320191",
        "journal": "J Neurotrauma 2012",
        "population": "5,007 TBI vs 25,035 comparison (Taiwan), 3-year follow-up",
        "cancer_estimate": {"measure": "malignant brain tumour HR, 3y", "value": 4.67, "ci": [1.84, 11.83]},
        "all_cause_smr": None,
        "confounders": {
            "healthy_worker": ("not_assessed", "down",
                               "insurance enrollees, not an occupational cohort"),
            "smoking": ("not_assessed", "down", "no smoking data"),
            "ses": ("controlled", "neutral",
                    "QUOTED: 'After adjusting for sociodemographic characteristics'"),
            "bmi": ("not_assessed", "down", "no BMI data"),
            "competing_risk": ("not_assessed", "up", "3-year window, few competing deaths"),
            "surveillance": ("present", "up",
                             "imaging after injury finds incidental tumours"),
        },
        "quoted_adjustment": "After adjusting for sociodemographic characteristics",
        "verdict": "CONFOUNDED — surveillance and reverse causation",
        "reason": (
            "Nine brain cancers in each cohort over three years. Both plausible explanations "
            "push the estimate UP, the same direction as the observed HR of 4.67. A head "
            "injury prompts imaging; imaging finds tumours already there. Three years is too "
            "short for a tumour to arise from the injury and be diagnosed."
        ),
    },
    {
        "id": "Munch 2015",
        "pmid": "25416827",
        "journal": "Neuro Oncol 2015",
        "population": "8.2 million Danes, 404,812 with structural brain injury",
        "cancer_estimate": {"measure": "malignant astrocytic tumour RR, 1-4y", "value": 1.14, "ci": [0.87, 1.46]},
        "cancer_estimate_2": {"measure": "RR, 5+ years", "value": 0.68, "ci": [0.49, 0.90]},
        "cancer_estimate_3": {"measure": "TBI RR, 5+ years", "value": 0.32, "ci": [0.10, 0.75]},
        "all_cause_smr": None,
        # REVISED: the first version listed only surveillance and competing risk and then
        # declared the effect "unexplained by any named confounder". That was circular.
        "confounders": {
            "healthy_worker": ("not_assessed", "down",
                               "whole-population register, so occupational selection is not the "
                               "mechanism — but the injured are not a healthy-worker cohort either"),
            "smoking": ("not_assessed", "down", "no smoking data in the abstract"),
            "ses": ("not_assessed", "down", "no SES adjustment reported in the abstract"),
            "bmi": ("not_assessed", "down", "no BMI data in the abstract"),
            "competing_risk": ("not_assessed", "up", "not addressed for the cancer endpoint"),
            "surveillance": ("present", "up",
                             "should operate in the 1-4y window, and the 1-4y RR is null"),
        },
        "quoted_adjustment": None,
        "verdict": "PROTECTIVE, AND NOT EXPLAINED BY THE TWO CONFOUNDERS THE ABSTRACT ADDRESSES",
        "reason": (
            "Largest study here and the only one with a long enough window to escape "
            "surveillance bias. The 1-4 year RR of 1.14 is null, exactly as detection bias "
            "would predict if that were the mechanism. The 5+ year RR of 0.68 (0.49-0.90) and "
            "the TBI 5+ year RR of 0.32 (0.10-0.75) run the opposite way to surveillance and "
            "to competing risk. BUT: smoking, SES and BMI are not assessed in the abstract, "
            "and all three would push the estimate DOWN. So the deficit is unexplained by the "
            "two confounders the paper addresses, and NOT unexplained by confounding in "
            "general. The earlier verdict overstated this."
        ),
    },
]


def ratio_to_all_cause(study):
    if not study.get("cancer_estimate") or not study.get("all_cause_smr"):
        return None
    return study["cancer_estimate"]["value"] / study["all_cause_smr"]


def bias_factor(p: float, q: float, R: float) -> float:
    """Approximate bias on a cause-specific SMR from one binary confounder.

    p = prevalence in the cohort, q = prevalence in the reference population,
    R = relative risk of the confounder for the cause of death.
    """
    num = 1.0 + p * (R - 1.0)
    den = 1.0 + q * (R - 1.0)
    return num / den if den else float("inf")


def sensitivity_bound(target_ratio: float, q: float = 0.20) -> dict:
    """What (prevalence, RR) pairs would pull the ratio down to target_ratio?

    We hold the reference-population prevalence q fixed at a stated value and
    solve for the cohort prevalence p required at several relative risks. If the
    required p is implausible (negative, or above 1), the confounder cannot
    explain the observation at that RR.
    """
    out = []
    for R in (1.5, 2.0, 3.0, 5.0, 10.0):
        # B = (1 + p(R-1)) / (1 + q(R-1)) = target  ->  solve for p
        den = 1.0 + q * (R - 1.0)
        need = target_ratio * den - 1.0
        p_req = need / (R - 1.0) if R != 1.0 else float("nan")
        out.append({
            "relative_risk": R,
            "required_cohort_prevalence": round(p_req, 3),
            "plausible": bool(0.0 <= p_req <= 1.0),
        })
    return {
        "target_ratio": round(target_ratio, 3),
        "reference_prevalence_assumed": q,
        "note": (
            "A confounder can explain the observed ratio only if the required cohort "
            "prevalence is between 0 and 1. A negative required prevalence means the "
            "confounder would have to be MORE common in the reference population than "
            "the cohort, which is the healthy-worker direction and is plausible; a value "
            "above 1 is impossible."
        ),
        "pairs": out,
    }


def main() -> int:
    print("=" * 78)
    print("WS7 (rev 2): adjudicating the contact-sport cancer mortality signal")
    print("=" * 78)

    for s in STUDIES:
        print(f"\n--- {s['id']}  (PMID {s['pmid']}, {s['journal']})")
        print(f"    population: {s['population']}")
        if s.get("cancer_estimate"):
            ce = s["cancer_estimate"]
            print(f"    cancer:     {ce['measure']} = {ce['value']} "
                  f"(95% CI {ce['ci'][0]}-{ce['ci'][1]})")
        else:
            print(f"    cancer:     {s['cancer_note']}")
        if s.get("all_cause_smr"):
            print(f"    all-cause:  SMR {s['all_cause_smr']}")
        r = ratio_to_all_cause(s)
        if r is not None:
            print(f"    ratio to all-cause: {r:.2f}")
        print("    confounders:")
        for name, (state, direction, note) in s["confounders"].items():
            print(f"      {name:16} [{state:13}] {direction:4}  {note[:70]}")
        if s.get("quoted_adjustment"):
            print(f"    QUOTED: \"{s['quoted_adjustment'][:100]}\"")
        print(f"    VERDICT: {s['verdict']}")

    # ---- sensitivity bounds for the studies that report enough ----
    print("\n" + "=" * 78)
    print("SENSITIVITY: how much unmeasured confounding would it take?")
    print("=" * 78)

    sens = {}
    phelps = next(s for s in STUDIES if s["id"] == "Phelps 2022")
    r_lung = ratio_to_all_cause(phelps)
    sens["Phelps 2022 lung"] = sensitivity_bound(r_lung)
    print(f"\nPhelps 2022 lung cancer: ratio to all-cause = {r_lung:.3f}")
    print("  required cohort prevalence of a confounder to explain the deficit:")
    for pair in sens["Phelps 2022 lung"]["pairs"]:
        print(f"    RR={pair['relative_risk']:>4}: p={pair['required_cohort_prevalence']:+.3f} "
              f"({'plausible' if pair['plausible'] else 'IMPOSSIBLE'})")

    # Munch: no all-cause SMR is reported, so no ratio-to-all-cause bound is possible.
    sens["Munch 2015"] = {
        "computable": False,
        "reason": (
            "The abstract reports no all-cause SMR for the cohort, so there is no denominator "
            "against which to compute a ratio, and no sensitivity bound can be derived from "
            "the abstract alone. The paper does not report enough to compute it."
        ),
    }
    print("\nMunch 2015: NO SENSITIVITY BOUND COMPUTABLE from the abstract —")
    print("  it reports no all-cause SMR, so there is no ratio to bound.")

    # Every study without a cancer estimate or without an all-cause SMR gets an
    # explicit "not computable" entry rather than silence.
    for s in STUDIES:
        key = s["id"]
        if key in sens:
            continue
        if not s.get("cancer_estimate"):
            sens[key] = {"computable": False,
                         "reason": "no cause-specific cancer estimate in the abstract"}
        elif not s.get("all_cause_smr"):
            sens[key] = {"computable": False,
                         "reason": "no all-cause SMR in the abstract, so no ratio to bound"}

    print("\n  computable bounds: " +
          ", ".join(k for k, v in sens.items() if v.get("pairs")))
    print("  not computable:    " +
          ", ".join(k for k, v in sens.items() if not v.get("pairs")))

    out = {
        "revision": 2,
        "revision_reason": (
            "Reviewer verdict 'weak' on revision 1. Four defects fixed: BMI assessed for zero "
            "of seven studies and no adjustment quoted (AC1); no sensitivity statement (AC3); "
            "the headline verdict was circular because Munch 2015's confounder list omitted "
            "healthy-worker, smoking, SES and BMI; and write_scope named paths that did not "
            "exist."
        ),
        "question": (
            "Is the lower cancer mortality reported in contact-sport cohorts biology, or "
            "confounding by fitness, smoking, SES, BMI and competing risk?"
        ),
        "answer": (
            "Neither, as stated. The cancer DEFICITS are confounded: healthy-worker selection "
            "plus lower smoking prevalence, and the one study that matched on deprivation "
            "still could not measure smoking. The short-term brain-tumour EXCESS after TBI is "
            "surveillance and reverse causation. The long-term Danish astrocytoma DEFICIT is "
            "unexplained by the two confounders that paper addresses (surveillance and "
            "competing risk) — but smoking, SES and BMI are NOT assessed, and all three push "
            "the estimate down. So it is not explained by confounding in general."
        ),
        "studies": STUDIES,
        "sensitivity": sens,
        "headline_correction": (
            "Revision 1 said 'PROTECTIVE, AND UNEXPLAINED BY ANY NAMED CONFOUNDER'. That was "
            "circular: only two confounders were named for Munch 2015 and the effect was then "
            "declared unexplained by them. Revision 2 completes the confounder list and "
            "downgrades the verdict to 'not explained by the two confounders the abstract "
            "addresses'."
        ),
        "what_would_settle_it": [
            "A cohort with MEASURED smoking, BMI and physical activity — none of these seven has it.",
            "Cause-specific cancer SMRs reported with a competing-risk inflation factor applied, the way Luster 2026 did for neurodegenerative death.",
            "A within-athlete comparison (Nguyen 2019 design) carried out for cancer rather than neurodegeneration.",
            "Follow-up longer than 3 years for the TBI question, since the Danish data show the sign flips after 5.",
        ],
        "refuses_to_claim": (
            "This note does NOT convert the inverse-comorbidity literature into evidence that "
            "contact sports protect against cancer. Inverse comorbidity between "
            "neurodegeneration and cancer is a population-level association with several "
            "competing explanations (competing risk, detection, shared genetic architecture); "
            "it is not a mechanism, and it does not license a claim about athletes."
        ),
        "honest_limitations": [
            "Every number is transcribed from a published abstract, not re-derived from cohort data.",
            "BMI is not assessed in ANY of the seven abstracts. That is a gap in the source literature, not in this analysis, but it limits every conclusion here.",
            "The ratio-to-all-cause arithmetic is a crude adjustment; it assumes the cause-specific and all-cause deficits arise from the same selection process.",
            "Only ONE study (Phelps 2022) reports both a cancer estimate and an all-cause SMR, so only one sensitivity bound is computable.",
            "Four of the seven studies report no cancer estimate in their abstract, so the adjudicable set is three.",
            "Abstract-level reading cannot detect a mis-specified model in the original paper.",
            "Not medical advice.",
        ],
        "medical_advice": False,
        "created_at": "2026-12-04",
    }
    with open("ws7_confounding_adjudication.json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)
    print("\nwrote ws7_confounding_adjudication.json", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
