# WS6: does CTE brain tissue carry excess somatic mutation?

**Date:** 2026-12-04
**Task:** G339:T011 (T11211)
**Code:** `ws6_somatic_mutation.py`
**Artifact:** `ws6_somatic_mutation.json`

**Not medical advice.**

---

## The question, and why it was stale

`research/notes/cte-and-cancer.md` §3 carried this row:

| Theme | CTE / TBI side | Cancer side | Strength |
|---|---|---|---|
| Somatic mutation | **Not measured in CTE** | Somatic SNVs accumulate in single Alzheimer's neurons | Untested in CTE |

**That row is out of date.** The question was answered in October 2025.

## The answer

**Dong G, Ma CC, Mao S, et al. "Diverse somatic genomic alterations in single neurons in chronic
traumatic encephalopathy." *Science* 2025;390(6772):eadu1351. doi:10.1126/science.adu1351.
PMID 41166474.**

Verbatim from the abstract:

> "Applying two single-cell whole-genome sequencing methods to hundreds of neurons from prefrontal
> cortex of **15 individuals with CTE and 4 with RHI without CTE**, we revealed **increased somatic
> single-nucleotide variants in CTE**, exhibiting a pattern previously reported in Alzheimer's
> disease (AD). Furthermore, we discovered **high burdens of somatic small insertions and deletions
> in a subset of CTE individuals**, resembling a known pattern, ID4, also found in AD."

And the interpretation:

> "Our results suggest that neurons in CTE experience stereotyped mutational processes shared with
> AD; **the absence of similar changes in RHI neurons without CTE suggests that CTE involves
> mechanisms beyond RHI alone.**"

**So: yes, CTE neurons carry excess somatic SNVs.** The finding is published, in *Science*, with a
matched RHI-without-CTE comparison arm that is the interesting part — repetitive head impacts alone
did not produce the signal; CTE did.

## Can this repository reproduce it? No, and not for lack of compute

The paper's own data-availability statement, verbatim:

> "Sequencing data generated in this study have been deposited in the **NIAGADS repository under
> accession number NG00183 with controlled use conditions** set by human privacy regulations.
> Previously published PTA data for neurotypical control can be downloaded from **dbGaP (accession
> number phs001485.v3.p1)**, and PTA data for AD can be downloaded from NIAGADS (accession number
> NG00121). **All the code used in this study is publicly available** at
> https://zenodo.org/records/15300743"

I checked every named resource:

| Resource | Access | Resolves |
|---|---|---|
| NIAGADS NG00183 (CTE sequencing data) | **controlled** | 200 |
| dbGaP phs001485.v3.p1 (control PTA data) | **controlled** | 200 |
| Zenodo 15300743 (all code) | **open** | 200 |
| NIAGADS NG00121 (AD PTA data) | **controlled** | 200 |

**One open resource, three controlled.** The code is public. The reads are not.

## Why bulk data cannot substitute

This is the part worth being precise about, because it is the obvious shortcut and it does not work.
Bulk brain RNA-seq cannot recover this signal for three independent reasons:

1. **It sequences transcripts, not the genome.** Most somatic variants are absent from the
   transcriptome entirely.
2. **RNA editing (A-to-I) produces apparent variants that are not genomic.** A bulk call set is
   contaminated by them.
3. **Germline variants dominate any bulk call set.** At bulk depth, a somatic variant at ~1% variant
   allele fraction is indistinguishable from sequencing error.

The original paper needed **single-cell whole-genome sequencing** precisely because those three
signals must be separated. Substituting a public bulk dataset would produce a number that looks like
a somatic burden and is not one.

## What this repository can and cannot do

**Can:**
- state the published finding with its PMID and verbatim abstract
- verify that every named data and code resource resolves
- state the access model of each resource honestly
- correct the "Untested in CTE" row

**Cannot:**
- re-derive the somatic SNV burden without the raw reads
- obtain those reads without a dbGaP/NIAGADS data access request
- substitute bulk RNA-seq (see above)

## What this changes in the record

The `cte-and-cancer.md` row marked **"Not measured in CTE"** and **"Untested in CTE"** must be
replaced. The honest entry is:

> Somatic mutation | **Increased somatic SNVs in CTE neurons** (Science 2025, PMID 41166474; 15 CTE vs
> 4 RHI-without-CTE, single-cell WGS); RHI alone did not reproduce the signal | Somatic SNVs also
> accumulate in Alzheimer's neurons | **Measured, and shared with AD**

## Honest limitations

1. **This reads the abstract and the availability statement, not the full methods or statistics.**
2. **The n is small**: 15 CTE and 4 RHI-without-CTE. The 4-donor comparison arm limits power, and the
   authors chose it by design.
3. **A patent application has been filed** around the findings, disclosed in the paper's
   competing-interests statement. That does not affect the result but is worth knowing.
4. **Resource liveness was checked on one date**; controlled-access landing pages change.
5. **No data access request was attempted**, so "cannot reproduce" is a statement about access, not
   about capability given access.
6. Not medical advice.

---

*Every count and status produced by `ws6_somatic_mutation.py` against PubMed E-utilities and live
HTTP checks, stored in `ws6_somatic_mutation.json`. Reproduce with `./run.sh`.*
