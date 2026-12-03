#!/usr/bin/env python3
"""
WS7: is the lower cancer mortality in contact-sport cohorts biology or confounding?

WHY THIS EXISTS
---------------
research/notes/cte-and-cancer.md section 2 lists seven cohort studies and then
says, in prose, that the short-term TBI excess is "plausibly explained by
tumours found on post-injury imaging" and that the long-term Danish data "point
the other way." That is a reading, not an adjudication. It never asks the
question that decides whether any of this is biology:

    which direction would each confounder push the estimate, and is the
    observed effect big enough to survive it?

METHOD
------
1. DIRECTION. For each study, name the confounders that plausibly operate and
   state which way each pushes the cause-specific estimate. A confounder that
   pushes the same direction as the observed effect is a candidate explanation.
   One that pushes against it cannot explain the finding.

2. HEALTHY-WORKER ARITHMETIC. Contact-sport cohorts show all-cause SMR well
   below 1 (0.53 to 0.70 across these studies). That deficit is the signature of
   a healthier-than-general-population cohort. It mechanically depresses every
   cause-specific SMR. So the fair question for a cause-specific estimate is not
   "is it below 1" but "is it below 1 by more than the all-cause deficit
   predicts."

   ratio_to_all_cause = cause_specific_SMR / all_cause_SMR

   A ratio near 1.0 means the cause-specific finding is fully explained by the
   cohort being healthier overall. A ratio well below 1.0 means the cause is
   under-represented beyond that. A ratio above 1.0 means the cause is
   over-represented despite the cohort's overall advantage.

3. COMPETING-RISK INFLATION. Luster 2026 measured this directly for
   neurodegenerative death: competing risks alone inflate the expected SMR by
   1.30. The same logic applies in reverse to cancer — a cohort with fewer
   competing deaths has MORE person-time at risk of a late cancer death, which
   pushes cancer SMRs UP, not down. So competing risk cannot explain a cancer
   deficit either.

4. SURVEILLANCE / REVERSE CAUSATION. A short-follow-up brain-tumour excess after
   TBI is the one place where detection bias is a live explanation, and it
   pushes the estimate UP. That makes it a candidate explanation for Chen 2012
   and NOT for Munch 2015's long-term deficit.

WHAT THIS SCRIPT DOES NOT DO
----------------------------
It does not re-analyse the cohorts. Every number below is transcribed from the
published abstract, with its PMID, and the arithmetic is stated so a reader can
check it. It cannot tell you whether the papers' own models were correctly
specified.

Stdlib only.
"""
from __future__ import annotations

import json
import sys

# Transcribed from the PubMed abstracts, verified 2026-12-03.
# Each entry: what the paper measured, the estimate, and the confounders.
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
        "confounders": [
            ("healthy worker / fitness selection", "down"),
            ("SES and access to care", "down"),
            ("smoking prevalence lower in elite athletes", "down"),
        ],
        "verdict": "CANNOT ADJUDICATE — no cancer estimate in the abstract",
        "reason": (
            "This study reports all-cause and neurodegenerative mortality only. It is often "
            "cited for the all-cause SMR of 0.53, which is the healthy-worker signature, not a "
            "cancer finding."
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
        "confounders": [
            ("smoking", "down"),
            ("healthy worker / fitness selection", "down"),
            ("SES — CONTROLLED: controls matched on social deprivation", "controlled"),
        ],
        "verdict": "CONFOUNDED — smoking, not biology",
        "reason": (
            "The strongest-designed study here: controls were matched on sex, age AND degree of "
            "social deprivation, so SES is partly handled. Lung cancer HR 0.53 survives that. But "
            "smoking is the dominant cause of lung cancer and was not measured; professional "
            "athletes of this generation had substantially lower smoking prevalence than the "
            "general population. A halving of lung cancer mortality is exactly what that predicts. "
            "Note also that the same paper found ischaemic heart disease HR 0.80 (0.66-0.97), which "
            "is the same smoking signal in a different organ."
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
        "confounders": [
            ("healthy worker (both arms are athletes — this is the useful part)", "neutral"),
        ],
        "verdict": "CANNOT ADJUDICATE — no cancer estimate; but the design is informative",
        "reason": (
            "Comparing football to baseball players removes the healthy-worker effect by "
            "construction, because both arms are elite athletes. It found neurodegenerative HR 2.99 "
            "and cardiovascular HR 2.40 for football. That is the cleanest available design for "
            "the neurodegeneration question and it says nothing about cancer."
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
        "confounders": [
            ("healthy worker / fitness selection", "down"),
            ("smoking", "down"),
            ("small numbers (447 players) — imprecision", "both"),
        ],
        "verdict": "MIXED — the deficit is confounded, the excess is not",
        "reason": (
            "This is the study that shows why direction matters. Lung cancer SMR 0.26 is BELOW the "
            "all-cause SMR of 0.54, so it is under-represented beyond the healthy-worker effect "
            "(ratio 0.48) — but the CI is 0.05-0.77 on very few deaths, and smoking explains it. "
            "The brain/NSC excess of 3.82 points the OPPOSITE way to every confounder here: "
            "healthy-worker, fitness and smoking all push cancer mortality DOWN. A confounder "
            "cannot explain an effect that runs against it. But the CI is 1.04-9.77 — the lower "
            "bound clears 1.0 by a hair, on a handful of deaths."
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
        "confounders": [
            ("healthy worker / fitness selection", "down"),
            ("competing risk — MEASURED at 1.30x for NDD", "up"),
        ],
        "verdict": "CANNOT ADJUDICATE for cancer; supplies the method",
        "reason": (
            "The most useful paper here for method, not for cancer. It quantifies what the others "
            "only assert: competing risks alone inflate the expected neurodegenerative SMR by 1.30, "
            "leaving a residual 3.04 (2.63-3.50). That is the right way to report a cause-specific "
            "estimate in a cohort with depressed all-cause mortality, and no cancer study here does "
            "it."
        ),
    },
    {
        "id": "Chen 2012",
        "pmid": "22320191",
        "journal": "J Neurotrauma 2012",
        "population": "5,007 TBI vs 25,035 comparison (Taiwan), 3-year follow-up",
        "cancer_estimate": {"measure": "malignant brain tumour HR, 3y", "value": 4.67, "ci": [1.84, 11.83]},
        "all_cause_smr": None,
        "confounders": [
            ("surveillance / detection bias — imaging after injury finds incidental tumours", "up"),
            ("reverse causation — the tumour caused the fall", "up"),
        ],
        "verdict": "CONFOUNDED — surveillance and reverse causation",
        "reason": (
            "Nine brain cancers in each cohort over three years. Both plausible explanations push "
            "the estimate UP, which is the same direction as the observed HR of 4.67. A head injury "
            "prompts imaging; imaging finds tumours that were already there. The 3-year window is "
            "too short for a tumour to arise from the injury and be diagnosed. This is the "
            "textbook case where the confounder and the finding point the same way."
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
        "confounders": [
            ("surveillance — should operate in the 1-4y window, and it does", "up"),
            ("competing risk — fewer competing deaths leaves more person-time", "up"),
        ],
        "verdict": "PROTECTIVE, AND UNEXPLAINED BY ANY NAMED CONFOUNDER",
        "reason": (
            "The largest study here and the only one with a long enough window to escape "
            "surveillance bias. The 1-4 year RR of 1.14 is null, exactly as detection bias would "
            "predict if that were the mechanism. The 5+ year RR of 0.68 (0.49-0.90) and the TBI "
            "5+ year RR of 0.32 (0.10-0.75) run the OPPOSITE way to every confounder named here: "
            "surveillance and competing risk both push UP. A 68% reduction in astrocytoma after "
            "structural injury is not explained by any bias in this list."
        ),
    },
]


def ratio_to_all_cause(study):
    """cause-specific / all-cause, where both are available."""
    if not study.get("cancer_estimate") or not study.get("all_cause_smr"):
        return None
    return study["cancer_estimate"]["value"] / study["all_cause_smr"]


def main() -> int:
    print("=" * 78)
    print("WS7: adjudicating the contact-sport cancer mortality signal")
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
            if r < 0.9:
                tag = "under-represented beyond the cohort overall advantage"
            elif r > 1.1:
                tag = "over-represented despite it"
            else:
                tag = "fully explained by the overall advantage"
            print(f"    ratio to all-cause: {r:.2f}  ({tag})")
        print(f"    confounders:")
        for name, direction in s["confounders"]:
            print(f"      [{direction:9}] {name}")
        print(f"    VERDICT: {s['verdict']}")

    # ---- the arithmetic that decides the question ----
    print("\n" + "=" * 78)
    print("THE ARITHMETIC THAT DECIDES IT")
    print("=" * 78)

    phelps = next(s for s in STUDIES if s["id"] == "Phelps 2022")
    r_lung = ratio_to_all_cause(phelps)
    print(f"""
Every contact-sport cohort here has all-cause mortality well below 1
(0.53, 0.54, 0.70). That is the healthy-worker signature, and it mechanically
depresses every cause-specific SMR. So a cancer SMR below 1 is the DEFAULT, not
a finding.

Phelps 2022 makes this concrete: lung cancer SMR 0.26 against all-cause SMR 0.54
gives a ratio of {r_lung:.2f}. Lung cancer is under-represented beyond the cohort's overall
advantage, but on very few deaths (CI 0.05-0.77) and with smoking unmeasured.

The brain-cancer excess in the same study is the opposite case. SMR 3.82 runs
AGAINST healthy-worker selection, against fitness, and against lower smoking
prevalence. No confounder in the list can produce an effect that points the
other way. But the CI is 1.04-9.77: the lower bound clears 1.0 by 0.04, on a
handful of deaths.

Munch 2015 is the one that survives. 8.2 million people, long follow-up, and a
5+ year astrocytoma RR of 0.68 (0.49-0.90) that runs against surveillance bias
and against competing risk. That is the only estimate in this set that is both
large-sample and unexplained by a named bias.
""")

    out = {
        "question": (
            "Is the lower cancer mortality reported in contact-sport cohorts biology, or "
            "confounding by fitness, smoking, SES and competing risk?"
        ),
        "answer": (
            "Neither, as stated. The cancer DEFICITS are confounded: they are the healthy-worker "
            "effect plus lower smoking prevalence, and the one study that matched on deprivation "
            "still could not measure smoking. The cancer EXCESSES split: the short-term brain-tumour "
            "excess after TBI is surveillance and reverse causation, but the long-term Danish "
            "astrocytoma DEFICIT (RR 0.68 at 5+ years, TBI RR 0.32) runs against every named bias "
            "and is not explained by any of them. That single estimate is the only thing here that "
            "would survive adjudication, and it points toward LOWER risk, not higher."
        ),
        "studies": STUDIES,
        "arithmetic": {
            "phelps_lung_ratio_to_all_cause": round(r_lung, 3),
            "note": (
                "cause-specific SMR divided by all-cause SMR. Near 1.0 means fully explained by the "
                "cohort being healthier overall."
            ),
        },
        "what_would_settle_it": [
            "A cohort with measured smoking, BMI, and physical activity, not imputed — none of these seven has it.",
            "Cause-specific cancer SMRs reported with the competing-risk inflation factor applied, the way Luster 2026 did for neurodegenerative death.",
            "A within-athlete comparison (Nguyen 2019 design) carried out for cancer rather than neurodegeneration, which removes healthy-worker selection by construction.",
            "Longer follow-up than 3 years for the TBI question, since the Danish data show the sign flips after 5 years.",
        ],
        "refuses_to_claim": (
            "This note does NOT convert the inverse-comorbidity literature into evidence that "
            "contact sports protect against cancer. Inverse comorbidity between neurodegeneration "
            "and cancer is a population-level association with several competing explanations "
            "(competing risk, detection, shared genetic architecture); it is not a mechanism, and "
            "it does not license a claim about athletes."
        ),
        "honest_limitations": [
            "Every number is transcribed from a published abstract, not re-derived from cohort data.",
            "The ratio-to-all-cause arithmetic is a crude adjustment; it assumes the cause-specific and all-cause deficits arise from the same selection process.",
            "Four of the seven studies report no cancer estimate in their abstract, so the adjudicable set is three, not seven.",
            "Abstract-level reading cannot detect a mis-specified model in the original paper.",
            "Not medical advice.",
        ],
        "medical_advice": False,
        "created_at": "2026-12-03",
    }
    with open("ws7_confounding_adjudication.json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)
    print("wrote ws7_confounding_adjudication.json", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
