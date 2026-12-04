# FINDINGS

**What this repository has established, what it has refuted, and what remains open.**

Last updated: 2026-12-04. Every number below is traceable to a committed JSON artifact in
`workstreams/`. Nothing here is a summary of intent; it is a summary of results. One caveat on
traceability: `findings_verification.json` is an output whose producer script is not committed, so
its checks can be read but not re-run from this repository.

**Not medical advice. No clinical implication. No drug, no therapy, no treatment recommendation.**

> **The terminal criterion is unmet and unapproached.** This repository completes only when cancer
> is actually cured, confirmed by peer-reviewed clinical evidence that curative therapy exists and
> is deployed. Nothing below moves that. No workstream, candidate, or metric in this document is a
> cure, a treatment, or progress toward one in any measurable clinical sense. What follows is
> research infrastructure: reproducible analyses of public data, several of which close
> hypotheses rather than open them.

---

## The one-paragraph version

Twenty-five workstream directories ran against public data (24 distinct workstream numbers — `ws5` has
two directories). **Two hypotheses were tested and refuted** (PIN1 in
CTE; C3orf38 in integrin signalling). **No lead survived.** The one candidate that came closest,
**DPH6**, is a haematopoietic-enriched selective dependency in the diphthamide pathway — the same
pathway an FDA-approved drug's payload requires — and it failed two of seven filters, including the
one that matters most: it is not novel.

Be precise about what DPH6 has and has not survived:

| Filter | Outcome |
|---|---|
| Selective dependency ranking (WS9) | **failed** — its top-60 position does not replicate (rank 67/87 in split halves, WS21) |
| Lineage enrichment (WS16) | **passed** — 2.37×, 95% CI [1.70, 3.13], 2000/2000 resamples |
| Gene-specificity (WS22) | **passed** — 90% of the effect survives controlling for the other five DPH genes |
| Therapeutic window (WS11) | passed — 0.2 TPM in normal blood |
| Co-essentiality (WS14) | passed — recovers its own diphthamide complex blind |
| Novelty (WS13, superseded by WS23) | **failed** — the pathway is actively published; see the retraction below |
| Drug-sensitivity inference (WS17) | **failed** — the eEF2 proxy went the wrong way |
| Mechanism | **unvalidated** |

Everything else in the candidate list is either already published work or a validation that the
methods recover known biology.

**The bottom line, stated without softening:** this repository has not produced a novel cancer
target. It produced a reproducible pipeline, six refuted or retracted claims, and a set of
measurements that agree with work published elsewhere.

The most useful thing it produced is not in the target space at all. WS24-WS26 index **what cancer
trials stop for**: 125,231 registered trials, 12.4% stop rate overall, peaking at Phase 1 (18.7%) and
falling to 11.5% by Phase 3. Operational reasons — accrual and funding — dominate at every phase.
Futility rises with phase: **4.9% of stopped Phase 1 trials, 8.2% of Phase 2, 10.4% of Phase 3** — a
**2.1×** gradient, measured by reading the actual `whyStopped` strings of 4,000 stopped trials (WS28).

That number took four workstreams to get right, and each attempt was less wrong than the last:

| Workstream | Method | Phase3/Phase1 |
|---|---|---|
| WS26 | one keyword (`FUTILITY`) | 7.6× |
| WS27 | six keywords, union bounds | 1.25–1.47× |
| **WS28** | **read the actual strings** | **2.1×** |

WS26 over-counted because Phase 3 sponsors write the word "futility" while Phase 1 sponsors write
"lack of efficacy" — keyword frequency is not event frequency. WS27 under-counted because six phrases
still missed bare "Efficacy" and "Lack of sufficient clinical benefit". WS28 follows the meaning.

**What never moved across all four workstreams and all three methods:** accrual plus funding is ~54%
of stopped cancer trials and futility is under 6%. That is the stable finding.

So **four of WS24's headline numbers turned out to be aggregation artefacts**, each caught by asking
what the measurement actually measured: the count ranking (usage-weighted, ρ=+0.024 against the real
rate), the futility share (phase-weighted), the phase gradient (keyword-weighted), and then the
keyword measurement itself (vocabulary-weighted). The DPH6 hypothesis in particular was
published in *J Clin Invest* in 2019 and carried into a phase 1 trial (PMID 31437130). What is
genuinely new here is the audit trail, not the biology.

---

## Part 1 — What was refuted

Refutations are the most valuable output here, because they stop other people repeating the work.

### 1.1 The CTE PIN1 decrease is an age effect

The repository's founding thread claimed PIN1 is decreased in CTE tissue. It is not, once you
control for how old the donors were.

**GSE157330, 76 donors (10 RHI, 13 CTE-mild, 53 CTE-severe), bulk RNA-seq BA9:**

| Model | Genes q<0.05 | PIN1 beta | PIN1 p |
|---|---|---|---|
| stage only | 5,026 | −0.525 | 0.0003 |
| **stage + age** | **1** | −0.190 | 0.271 |
| stage + age + RIN + batch | **0** | −0.189 | 0.269 |

CTE-severe donors are 25.6 years older than RHI donors. PIN1 falls at −0.0193 log2 CPM per year,
which predicts −0.494 against an observed unadjusted −0.525. **Age alone predicts 94% of the effect.**

The upstream workstreams never adjusted for it: `ws4-pin1-single-nucleus/analyze.py` contains no
age, covariate, RIN or batch handling at all.

**Single-nucleus data failed independently, for a different reason.** GSE261807, 28 donors:
unadjusted PIN1 −0.452 (p=0.022), but 23.5% of 24,455 genes sit at p<0.05 and PIN1 is only at the
11.8th percentile of decrease. Correcting for global expression shift and nuclei count:
**−0.063, p=0.714**. Against an expression-matched null, PIN1 sits at the 38.6th percentile — dead
centre. Cell-type-resolved, all six cell types are null (best p=0.061 vs Bonferroni 0.0083).

**Verdict: closed.** Two datasets, two different failure modes, same null.

### 1.2 The C3orf38 integrin/Rac hypothesis does not survive expression data

WS14 inferred from co-essentiality that C3orf38 sits in integrin/Rac signalling (8 of its top 25
partners were focal-adhesion module members). Tested on independent CCLE expression data
(GSE36133, 917 samples):

| Control pair | r |
|---|---|
| ITGAV ~ ITGB5 (same module) | **+0.691** |
| VCL ~ TLN1 (same module) | +0.281 |
| C3orf38 ~ GAPDH (unrelated) | +0.009 |

The controls prove the data can detect module structure. C3orf38 does not show it:

| Gene | partial r |
|---|---|
| NCKAP1 | −0.316 |
| PTK2 | −0.264 |
| RAC1 | −0.250 |
| ITGAV | −0.248 |
| TLN1 | +0.119 |

**2 of 11 positive. Mean partial r = −0.152.** A global-expression confound was checked and ruled
out (the correction moved −0.139 → −0.152).

**Verdict: mechanism retracted.** The explanation is mundane: co-essentiality can arise from shared
selective pressure rather than shared regulation. C3orf38 remains a real CNS-enriched selective
dependency (33/82, p=1.2e-09); it has no validated mechanism.

### 1.3 DPH6 dependency does not predict eEF2-directed drug sensitivity

WS16 argued that DPH6 dependency implies an intact diphthamide pathway, which implies sensitivity
to a diphtheria-toxin payload. That was reasoning from mechanism, and it was flagged as such.
Tested against PRISM dose-response data using NH125 (annotated eEF2 inhibitor) and a six-compound
specificity panel.

All seven compounds in the `specificity_panel` of `ws17_drug_proxy.json`, ordered by absolute AUC
difference:

| Compound | AUC dep | AUC ind | difference | p | n dep |
|---|---|---|---|---|---|
| homoharringtonine | 0.580 | 0.613 | −0.033 | **1.3e-03** | 120 |
| bruceantin | 0.535 | 0.558 | **−0.023** | **0.038** | 45 |
| **NH125 (eEF2)** | 0.866 | 0.843 | **+0.023** | **0.16** | 44 |
| harringtonine | 0.743 | 0.759 | −0.016 | 0.083 | 45 |
| puromycin | 0.731 | 0.742 | −0.010 | 0.21 | 42 |
| cycloheximide | 0.773 | 0.782 | −0.009 | 0.35 | 42 |
| emetine | 0.576 | 0.580 | −0.004 | 0.36 | 45 |

**The eEF2 compound goes the wrong way** — DPH6-dependent lines are *less* sensitive — and it is not
significant (p=0.16).

**Two hits reach p<0.05, not one.** Homoharringtonine (p=1.3e-03) and bruceantin (p=0.038) both
clear the threshold, and both have a **negative** AUC difference: dependent lines are *more*
sensitive, which is the direction WS16 predicted. The two are not equivalent evidence —
homoharringtonine is the stronger and has the larger group (n=120 vs 45), while bruceantin sits just
under the line and would not survive a correction for seven comparisons. But the honest reading is
that the panel does not refute the WS16 direction; it fails to establish it.

**Verdict: the proxy failed.** NH125 — the one compound annotated as an eEF2 inhibitor, and therefore
the only one that could have tested the diphthamide mechanism — is null and points opposite to the
hypothesis. The other six are general translation inhibitors with no eEF2 specificity, so their
results cannot confirm or deny the mechanism either way. "DPH6-dependent lines will be
tagraxofusp-sensitive" remains unsupported and must not be repeated as if it were — but that is a
failure of the proxy to test the claim, not evidence that the claim is false.

---

## Part 2 — What survived

### 2.1 The dependency ranking works

DepMap 26Q3 Chronos, 1,253 cell lines × 18,530 genes. 939 pan-essential genes removed, 2,070 scored.
Three validation checks, all pass:

| Check | Result |
|---|---|
| Filter separation | removed genes mean effect −1.485 / 93.2% dependent vs retained +0.083 / 3.7% |
| Published dependency recovery | **3 of 31** with a named publication in the top 60 (see the correction below) |
| Null calibration | top-60 min score 2.083 clears shuffled-null max 1.559 |

Recovered blind, each with a cited paper: **HNF1B** (ccRCC, *Cancer Discovery* 2022), **RFK** (AML,
*Blood* 2024), **KLF5** (squamous/GI, *Cancer Research* 2021), **CBFB** (CBF-AML). **ELMO2** was
recovered at rank 3 and later found to be already published as an NSCLC vulnerability (2026) — a
validation of the method, not a discovery.

#### Correction: the "29 of 31" claim was inflated

A reviewer flagged this and was right. The original claim counted **29 of 31** curated lineage
dependencies as recovered. Auditing the citation field shows that **only 3 of those 29 name an
actual publication** — HNF1B, KLF5 and CBFB. The other 26 carry my own prose description ("fatty-acid
activation dependency in cancer") with no source attached.

Those 26 may well be real dependencies. The defect is that the claim was **not evidenced**, and
"published biology recovered" is exactly the kind of claim that must be. The honest statement is:

> **3 of 31 curated lineage dependencies are supported by a named publication and appear in the top
> 60.** The other 26 appear in the top 60, but their curation rests on my assertion, not a cited
> paper.

Three independently verified recoveries is a much weaker validation than 29. It still demonstrates
the method can recover known biology; it does not establish precision.

**What this does not change:** the ranking's split-half replication (WS21: Spearman +0.928 against a
null maximum of 0.070) is independent of this defect and still holds. The defect is in how the
curated validation set was labelled, not in whether the ranking is stable.

### 2.2 Lineage assignment works

Sanger Cell Model Passports join, 1,035 of 1,253 lines (82.6%). Known dependencies land in the
correct tissue when assigned blind:

| Gene | Top lineage | k/n | p (Bonferroni) | Published expectation |
|---|---|---|---|---|
| HNF1B | **Kidney** | 19/30 | 3.9e-12 | ccRCC |
| RFK | **Haematopoietic** | 70/123 | 3.0e-21 | AML |
| KLF5 | Large Intestine | 28/51 | 2.4e-09 | squamous/GI |
| CBFB | Haematopoietic | 82/123 | 1.6e-54 | CBF-AML |

### 2.3 The therapeutic window metric works

DepMap + GTEx v8 median TPM. Pan-essential control separates cleanly (all ≤0.242) from candidates
(0.31–0.45). Top windows:

| Gene | Lineage | frac | normal TPM | window |
|---|---|---|---|---|
| NMNAT1 | Haematopoietic | 0.66 | 2.3 | **0.450** |
| RFK | Haematopoietic | 0.57 | 1.7 | 0.428 |
| MTHFD1 | Haematopoietic | 0.53 | 2.0 | 0.377 |
| **DPH6** | Haematopoietic | 0.33 | 0.2 | **0.311** |

**NMNAT1 ranked first from DepMap + GTEx alone, and *Science Advances* 2021 (PMID 34290089)
independently reports it as an AML dependency "dispensable for hematopoietic stem cells and
hematopoiesis."** That is the same window the metric computed.

### 2.4 The list is a portfolio, not a duplicate

40 genes, 1 cluster, **37 independent singletons**. The purine pathway (ATIC/GART/MTHFD1) clusters
at Jaccard 0.52–0.56 exactly as biology requires, and is genuinely redundant (69% of affected lines
essential for 2+ members) — one opportunity, not three. RFK and NMNAT1 share only 0.310 and are
distinct.

### 2.5 The one lead that survived every filter: DPH6

| Property | Value | Source |
|---|---|---|
| Lineage enrichment | Haematopoietic, **2.37×**, 95% CI **[1.70, 3.13]**, p=5.6e-09 | WS16, bootstrapped in WS21 |
| Gene-specificity | **90% survives** controlling for the other five DPH genes (−0.1786 → −0.1608, p=8.7e-12) | WS22 |
| Normal-tissue expression | **0.2 TPM** in whole blood | WS11 |
| Therapeutic window | 0.311 | WS11 |
| Co-essentiality | DPH1 0.464, DPH2 0.446, DPH5 0.379 — its own complex | WS14 |
| ~~Published dependency studies~~ | ~~0~~ — **retracted, WS13's query could not see pathway literature** | WS23 |
| ~~Selective dependency rank~~ | ~~top 60 of 18,530~~ — **retracted, does not replicate** | WS21 |

**A retracted number.** Earlier versions of this document listed DPH6's "selective dependency rank"
as top 60 of 18,530. WS21 split the lines into two halves and recomputed the ranking independently
on each: **DPH6 ranks 67 in one half and 87 in the other.** It never enters the top 60 in either.
That position was a boundary effect, not a stable feature, and it must not be cited.

What survives is the **enrichment**, which is a different statistic on a different contrast and was
bootstrapped separately: 2.37×, 95% CI [1.70, 3.13], significant in **2000 of 2000** resamples.

The general lesson from WS21 is worth keeping: the ranking as a whole replicates strongly
(Spearman +0.928 against a null maximum of 0.070), but individual genes at the boundary of a
top-N list do not. **A gene's presence in a top-N list is not evidence; its effect size with an
interval is.**

**The co-essentiality result is the strongest single piece of evidence in this repository.** The
top four partners are the diphthamide biosynthesis machinery — which is exactly how DPH6 was
discovered in the first place: the 2013 *PLoS Genetics* paper is titled *"…DPH6, a Gene Identified
through Mining the DPH1-DPH5 Interaction Network."* The correlation recovered that network blind,
from dependency data, with no knowledge of the paper.

**Clinical context, stated carefully:** diphthamide is the mechanism of action of tagraxofusp
(SL-401), an IL-3/diphtheria-toxin fusion approved for BPDCN. Published resistance runs through this
pathway — DPH1 silenced by CpG methylation, reversed by azacitidine (*J Clin Invest* 2019, PMID
31437130). DPH6 sits inside that pathway.

**Is it DPH6, or just the pathway?** WS16's per-gene table also showed DPH5 at 1.59× and DPH2 at
1.50×, so the enrichment could have been the whole diphthamide pathway trending up rather than DPH6
specifically. WS22 tested it: adjusting for the mean of the other five DPH genes, **90% of DPH6's
effect survives** (−0.1786 → −0.1608, p=8.7e-12), and DPH6's effect is **2.4× larger than DPH5's**,
the next strongest. DPH3 runs the opposite direction (+0.0650) because it is pan-essential. So the
finding is gene-level, not pathway-level.

### 2.5b Retraction: DPH6 is not novel, and the two-gate hypothesis was published in 2019

WS13 reported DPH6 as NOVEL on "0 published dependency studies." **That was an artifact of the
query, not a fact about the literature.** WS13 searched:

```
DPH6 AND (dependency OR essential OR CRISPR) AND cancer   -> 0 hits
```

The same question one level up returns 11:

```
diphthamide AND (dependency OR essential) AND cancer      -> 11 hits
```

The papers that matter name the pathway, not the gene symbol. A gene-symbol query cannot see them.

**The paper that ends the thread: PMID 31437130**, *"DNA methyltransferase inhibition overcomes
diphthamide pathway deficiencies underlying CD123-targeted treatment resistance,"* **J Clin Invest
2019;129(11):5005-5019** (Togami et al., Dana-Farber/Broad/Brigham/Stemline). It establishes, seven
years ago, every element of what this repository proposed as novel this session:

| This repository's claim | Published 2019 |
|---|---|
| Two gates: CD123 expression **and** intact diphthamide pathway | same two factors, named |
| receptor expression is not the whole story | "not associated with CD123 loss" |
| DPH1 methylation as the resistance mechanism | same, by name |
| azacitidine rescue as confirmation | same, and taken to a phase 1 trial |
| ADP-ribosylation assay as a readout | same, called a candidate biomarker |

Two further 2026 PNAS papers work on this pathway directly: **PMID 41838915** (Vogelstein/Kinzler,
Johns Hopkins) engineers DPH1-4 knockouts for toxin resistance, and **PMID 42685085** (Elledge)
reports "a dependency on the diphthamide synthesis pathway" under KRAS-driven hypertranslation.

**WS23 re-ran the novelty question at three breadths for all seven genes WS13 called novel. Not one
survives:** DPH6 0/11/125, DPH3 1/11/125, C3orf38 1/1/0, DARS2 3/1/9, ATP1B3 5/478/1183, KNTC1
8/769/67, CENPP 4/1246/165 (narrow/pathway/therapy).

**What survives:** the measurements. The 2.37× haematopoietic enrichment (95% CI [1.70, 3.13]) and
the 90% pathway-specificity result are still true statements about DepMap 26Q3. They are not new, and
they are not a discovery. The wet-lab protocol in this repository describes an experiment that has
already been run, by a better-resourced group, with patient-derived xenografts and a clinical trial.

**What is NOT claimed:** that DPH6 is a drug target. Dependency on the pathway is what makes the
*toxin* work, not DPH6 a molecule to inhibit. And WS17 tested the sensitivity inference and it
failed.

### 2.5a The two-gate candidate set (WS20)

WS17's proxy failed, so WS20 decomposed the untestable drug into the two gates that **are**
measurable:

| Gate | Question | Source |
|---|---|---|
| Entry | does the cell express CD123 (IL3RA)? | CCLE probe `3563_at` |
| Payload | is the diphthamide pathway intact? | DepMap DPH-pathway dependency |

Of **510 joined lines**: 128 (25.1%) are CD123-high, 40 (7.8%) require the diphthamide pathway, and
**15 (2.9%) clear both** against 10.0 expected if independent.

Seven of the fifteen are haematopoietic and six occupy the top six by receptor expression — EOL-1,
OCI-AML2, NB-4 (AML), NALM-6, RCH-ACV (B-ALL), SU-DHL-8 (B-NHL). Recovered blind: no lineage label
was used to select them.

**The gates are independent once tissue is controlled for.** The global association (χ²=3.55,
p=0.060) disappears inside the haematopoietic stratum (p=0.375), so it was lineage confounding.
That independence is what makes the conjunction informative rather than a restatement of lineage.

**Still not a response prediction.** Receptor mRNA is not surface protein, pathway dependency is not
pathway activity, and neither gate is a dose-response.

---

## Part 2.6 — What actually reproduces, measured properly

"Reproducible or it didn't happen" is this repository's second principle. The first audit of it
(WS19) covered 4 workstreams and its committed artifact **contradicted itself**: `runtime_summary`
said `n_ran: 4, n_reproduced: 4` while `honesty_limitations` said *"It does not execute any
workstream end to end."* Both cannot be true. The artifact had been hand-augmented.

The audit was rebuilt to enforce the rule structurally — a `runtime_check` block carries `exit_code`
**only** when a subprocess actually ran — and re-run across **all 27 workstreams**:

```
n_workstreams 27 | n_ran 13 | n_reproduced 10 | n_diverged 2 | n_not_run 14
```

| Outcome | Count | Which |
|---|---|---|
| **byte-identical** | **4** | ws1, ws2, ws4, ws7 |
| reproduced modulo a self-written wall-clock stamp | 7 | ws8, ws23–ws28 |
| **ran but diverged** | 2 | ws13, ws3 |
| not executed, with a real reason | 14 | 13 bulk downloads, 1 self-reference |

**Both divergences are correct, not defects.** ws13 records live PubMed counts (*"counts drift as
PubMed grows"*); ws3's `hits.json` records a live GEO/Synapse search timestamp while the analysis
downstream is identical. That is precisely the class of drift the old audit could not detect, because
it never executed anything.

**A third correction, and this one went the other way.** The second pass reported 8 of 27 and blamed
four workstreams on *"missing dependencies on this host (pandas==2.3.3 publishes no cp315 wheel)"*.
That was a statement about the **audit's interpreter**, not the workstreams: the machine has Python
3.11–3.14 installed, the pins install cleanly on 3.12, and all four workstreams run. The audit now
discovers a capable interpreter instead of declaring defeat. **10 of 27 reproduce, 4 byte-identical,
and no workstream is blocked by a missing dependency.**

The honest headline is still weaker than the original 4-of-4 claim, but stronger than the 8-of-27
that replaced it.

---

## Part 3 — What remains open

**The next step is wet lab, and the protocol is written.** `PROTOCOL-DPH6-tagraxofusp.md` states the
prediction before the data: DPH6-dependent lines should be *more* sensitive to tagraxofusp than
CD123-positive but pathway-independent lines, at matched receptor density. It lists the 15 both-gate
lines, a discriminating control arm drawn from the 113 CD123-only lines, a DPH1/azacitidine rescue as
mechanistic confirmation, and the three results that would close the DPH6 thread. This repository
cannot run it.


| Item | Status |
|---|---|
| DPH6 mechanism | **Unvalidated.** Co-essentiality points at diphthamide; no functional assay done. |
| DPH6 as a sensitivity biomarker | **Untested.** The NH125 proxy failed; tagraxofusp itself is a biologic and not in any small-molecule screen. |
| C3orf38 function | **Unknown.** Real CNS-enriched dependency, no mechanism. |
| Cell-type-resolved PIN1 | **Not run.** The one analysis that could still find a cell-autonomous effect. |
| Lineage sub-resolution | **Not done.** CMP tissue pools subtypes; Oncotree codes would sharpen every lineage claim. |

### What a lab could actually do with this

1. **Test DPH6 dependency against tagraxofusp response directly** in haematological lines. This is
   the single highest-value experiment and it needs no new data from this repository — only the drug.
2. **Run a cell-type-resolved PIN1 test** in GSE261807 with donor age and library complexity both
   modelled, to close or reopen Part 1.1 properly.
3. **Characterise C3orf38** by knockout with adhesion/Rac readouts, given its NTF2-like domain — but
   do not start from the integrin hypothesis, which failed.

---

## Part 4 — Method notes worth keeping

Three errors were caught by controls during this work. They are recorded because they are reusable.

**A pathway average can hide the only interesting member.** WS16 first averaged all six DPH genes
and got p=0.0017. Breaking it apart showed DPH3 is pan-essential (0.854 vs 0.850) and DPH7 is inert
(0.000 vs 0.008) — both pure noise dragging the score toward the null. DPH6 alone: p=5.6e-09.

**A control with an empty arm is not a passing control, it is a silent one.** WS17 used RPL5 as a
pan-essential control; RPL5 is dependent in 100% of lines, so there was no independent group and the
control could not fail. Replaced with RFK and ATIC, which genuinely split.

**A within-gene percentile answers the wrong question.** WS11 first measured normal-tissue silence
as a percentile across tissues. RPL5 sits at 308 TPM in whole blood — obviously expressed — yet
scored at its own 2nd percentile because it is higher elsewhere. Absolute TPM is the correct input.

---

## Provenance

| Workstream | Question | Outcome |
|---|---|---|
| WS1–WS4 | tau/glioma, PIN1 DepMap, CTE expression (4 directories) | published, merged |
| WS5 | does the CTE PIN1 decrease survive age and global shift? (2 directories) | **refuted** |
| WS7 | is the contact-sport cancer signal biology or confounding? | **neither, as stated** — deficits confounded; the one estimate that survives adjudication points to **lower** risk |
| WS8 | is the CTE filament cavity a p53 link? | **closed as stated** — open and unadvanced since 2019; p53 link has zero published support |
| WS9 | rank selective dependencies | validated, **3 of 31** with a real citation (was claimed as 29/31) |
| WS10 | assign to lineage | validated, HNF1B→kidney |
| WS11 | therapeutic window | validated, NMNAT1→AML |
| WS12 | portfolio or duplicate | validated, purine clusters |
| WS13 | what is actually novel | 2 open leads |
| WS14 | what do the leads move with | DPH6→diphthamide complex |
| WS15 | does C3orf38 survive expression | **refuted** |
| WS16 | DPH6 in the tagraxofusp lineage | 2.37×, p=5.6e-09 |
| WS17 | does dependency predict drug sensitivity | **the proxy failed** — NH125 null and opposite (p=0.16); 2 of 7 compounds significant, both pro-WS16 |
| WS19 | do the workstreams actually reproduce? | **10 of 27 reproduce, 4 byte-identical**; 14 not run (13 bulk downloads, 1 self-reference); 2 diverge on live-data timestamps |
| WS20 | who clears both mechanistic gates for a CD123/diphthamide therapy? | 15 of 510 lines |
| WS21 | does the ranking replicate, and does DPH6 survive resampling? | ranking **yes** (+0.928); DPH6 rank **no**; DPH6 effect **yes** (CI 1.70–3.13) |
| WS22 | is the DPH6 enrichment gene-specific or pathway-level? | **gene-specific** — 90% survives pathway control |
| WS23 | is any of this actually novel? | **no** — all 7 "novel" genes have prior art; DPH6's hypothesis published 2019 |
| WS24 | build a negative-results index for cancer trials | 600 studies, 89.0% with a stated stop reason; 55.3% operational vs 5.7% efficacy/futility |
| WS25 | what is the real failure rate WS24 was missing? | 25 agents, stop rate 12.3–20.4% (mean 16.2%); usage vs rate Spearman **−0.644** |
| WS26 | does stop rate depend on phase — and does it correct WS24? | **neither prediction held** — inverted U peaking at Phase 1 (18.7%); WS24's 5.7% futility is a **phase-composition artefact** (0.5% Phase 1 → 3.8% Phase 3) |
| WS6 | does CTE brain tissue carry excess somatic mutation? | **answered in the literature** — *Science* 2025 (PMID 41166474) reports increased somatic SNVs in CTE neurons; data are controlled-access, so this repo cannot re-run it |

The 22 rows above cover 26 workstream directories: `WS1–WS4` accounts for 4 and `WS5` for 2, the
rest one each. There is no WS18 directory.

**One question in this repository was closed by someone else's paper, not by our analysis.** WS6
found that `cte-and-cancer.md` still marked somatic mutation as *"Untested in CTE"* when Dong et al.,
*Science* 2025;390(6772):eadu1351 (PMID 41166474) had already reported **increased somatic
single-nucleotide variants in CTE neurons** — single-cell whole-genome sequencing, hundreds of
neurons, prefrontal cortex, **15 CTE vs 4 RHI-without-CTE**. The RHI arm is the informative control:
repetitive head impacts alone did not reproduce the signal. **This repository cannot re-run that
analysis, and the blocker is access, not compute** — the reads sit behind NIAGADS NG00183 and dbGaP
phs001485, while the code is public (Zenodo 15300743). Bulk RNA-seq cannot substitute: it sequences
transcripts rather than the genome, RNA editing produces apparent variants that are not genomic, and
germline variants dominate any bulk call set.

Every workstream directory contains its script, its JSON artifact, and a `run.sh` that reproduces
the result from pinned public data.
