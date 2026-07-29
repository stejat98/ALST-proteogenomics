# Methods (draft) — ALST genome-wide association study (UK Biobank)

**Status:** working draft for manuscript methods / supplementary methods  
**Last updated:** 2026-04-30  
**Related:** MR pre-spec `alst_paper/STEP3_MR_PRESPEC.md` (outcome = ALST summary statistics from the analysis below)

---

## 1) Estimand (GWAS)

We estimated the **additive genetic association** with **appendicular lean soft tissue (ALST)** in a **BMI‑adjusted** model: effects are for ALST *conditional on* measured **body-mass index (BMI)** and the other pre-specified covariates, not a marginal association with lean mass. This is a **distinct estimand** from the observational proteome-wide model in which protein–ALST associations are reported with BMI in the multivariable adjustment set; here the outcome trait is the same (ALST) but the exposure is **genome-wide common genetic variation** analyzed with **REGENIE**.

*Fill for submission:* one sentence clarifying that GWAS ALST\|BMI is used as the **SNP–ALST** summary-statistic outcome for pre-specified two-sample MR, separate from the **protein–ALST\|BMI** PWAS estimand.

---

## 2) Study sample (UK Biobank)

*Fill:* UK Biobank application / approval text, baseline *N*, ancestry restrictions if any.

**Analysis stratum (implementation):** **Full** UK Biobank glycemic/anthropometric analytic frame as defined in the project’s main phenotype/covariate object (see `scripts/generate_inputs.R` and project RDS paths). *Replace with the exact inclusion rules you will state in the paper (e.g. all participants with non-missing ALST and covariates in the full stratum).*

**Split for proteomics / hallmarks (MR design):** Hallmark-traits GWAS, including **ALST**, is run in the **proteomics held-out** sample: individuals **not** in the Olink / proteomics GWAS EID list (`eid` ∉ `olink_eids_for_proteins_gwas`), so that protein GWAS and hallmark trait GWAS do not share the same individuals. *Report held-out *N* for the ALST GWAS row in the paper.*

---

## 3) ALST phenotype

**Definition (continuous, kg):** ALST is derived from the UK Biobank DEXA-related field **fat-free mass of arms + legs (Field 23129)**, with sex in the project coding (`x.sex`, female = 0, male = 1 unless your pipeline documents otherwise):

\[
\mathrm{ALST} = 0.958 \times \mathrm{f.23129.0.0} - 0.166 \times \mathrm{sex} - 0.308
\]

If Field 23129 is not present in the main analytic table, the pipeline merges baseline columns from the UKB resource **`ukb34521.fst`** (configurable via `UKB34521_FST`).

*For the manuscript:* cite the UK Biobank field and any primary literature for appendicular lean mass / DEXA, and state that ALST is **sex-adjusted in the construction** in addition to covariate adjustment below if that matches your reporting.

---

## 4) Covariates (REGENIE `covar.txt`)

Covariates follow the project **adjustment set** in `generate_inputs.R` (e.g. age, sex, genotyping / PCs as already used across strata—*enumerate exactly from `create_regenie_inputs` / adjustments file for the paper*).

**ALST-specific:** For the ALST **BMI‑adjusted** analysis, **BMI is included in the covariate file** for REGENIE so that the fitted model conditions on measured BMI (implementation message: *“BMI-adjusted / lean conditional on body size”*). *List all covariate columns in supplementary table 1.* If BMI is missing for a stratum, the code warns and GWAS is not BMI-adjusted—*confirm this did not occur for the final paper run*.

---

## 5) Genotype data and quality control (implementation summary)

**Software:** **REGENIE** (v4.x as logged in the run, e.g. 4.1.2) for genome-wide association in unrelated samples with a **Firth / continuous** default appropriate to ALST (continuous).

**Step 1 (null model / ridge BLUP):** Imputed **BGEN** for chromosome **22** (single chromosome for the null; project paths under the shared UKB genetics tree), with **pre-filtered** SNP lists (e.g. MAF-based `chr22_maf0.001.snplist`) and **subset-specific** low-variance / MAC checks (e.g. PLINK scan on the analysis sample) with problematic SNPs added to an exclude list, `--bsize` and `--lowmem` as in `run_regenie_array.sh`. *For methods text, summarize as “MAF and MAC / variance filters to avoid monomorphic and low-MAF genotypes in the analysis subset.”*

**Step 2 (per-chromosome association):** For chromosomes **1–22**, **PLINK BED/BIM/FAM** format (`--bed` prefix) consistent with the same UKB imputation/convert build as step 1, **block size 400**, **8** threads, outputs per chromosome: `regenie_step2_{PHENO}_chr*_{PHENO}.regenie` (and logs).

*Fill:* imputation panel, genome build (GRCh37/hg19 vs GRCh38/hg38), and exact UKB data freeze—must match the MR outcome harmonization and colocalization.

---

## 6) Analysis workflow (reproducibility)

| Step | Script / driver |
|------|-----------------|
| Input tables → `pheno.txt` / `covar.txt` | `regenie_pipeline/scripts/generate_inputs.R` |
| REGENIE step 1 + 2 (single phenotype) | `regenie_pipeline/scripts/run_regenie_array.sh` |
| ALST + BMI in covariates, full stratum, hallmarks held-out, proteins skipped | e.g. `submit_regenie_alst_full_bmiadj.sh` with environment variables as documented in that file |

**Output location (scratch / team storage):** *fill final path* — step 2 per-chromosome **`.regenie`** files; concatenate or post-process to **summary** format for download / MR (CHR, POS, effect/other allele, beta, SE, *p*, *N*). *List checksum or run date in supplement.*

**Resume / re-run policy:** The pipeline can skip completed step-2 chromosomes when resuming; full reset requires regenerating inputs and matching null model. *Cite the exact commit or date-stamped run for the paper’s summary statistics.*

---

## 7) Manuscript-ready paragraph (paste and tighten)

*Genome-wide association analysis of ALST (kg), computed from UK Biobank DEXA field 23129 with sex in the project-specified transform, was performed using REGENIE in \[N\] unrelated participants in the full analytic stratum, excluding individuals in the Olink proteomics discovery set so that proteome-wide and hallmark GWAS are non-overlapping. The model included \[list PCs and key covariates\] and **body-mass index** to obtain genetic associations with ALST **conditional on** BMI. Step 1 used chromosome 22 imputed genotypes to fit a whole-genome null model; step 2 tested additive effects across autosomes with software defaults as above and SNP filters appropriate for a subset of the UK Biobank. Summary statistics for autosomal variants were used as the outcome in pre-specified two-sample Mendelian randomization (separate pre-spec).*

---

## 8) Mendelian randomization: pQTL → ALST

### 8.1 Sample independence (no data leakage)

The exposure and outcome GWAS use **strictly non-overlapping samples** within UK Biobank:

- **Exposure (protein pQTL):** BMI-adjusted GWAS of 7 circulating proteins (ACAN, FGF21, GDF15, GHR, IGFBP2, IGFBP3, LEP) in the **Olink proteomics-only** subsample (N ≈ 47–48K per protein).
- **Outcome (ALST):** BMI-adjusted GWAS of appendicular lean soft tissue in the **hallmarks held-out** sample (N = 412,246), defined as all full-stratum individuals **not** in the Olink EID list.

EID overlap was programmatically verified to be **zero** (enforced in `generate_inputs.R`: `eid %in% olink_eids` vs `eid %notin% olink_eids`). This design satisfies the two-sample MR assumption that exposure and outcome summary statistics are estimated in independent samples, preventing winner's curse and overfitting bias.

### 8.2 Exposure GWAS: BMI-adjusted pQTLs

For each of 7 pre-specified proteins with Olink assays in UK Biobank, we performed a genome-wide association analysis using REGENIE with the same covariate set as the ALST GWAS (age, sex, genetic PCs, assessment center, etc.) **plus BMI**. Adjusting the protein GWAS for BMI ensures the MR estimand is consistent: the genetic instrument indexes protein variation *independent of BMI*, and the outcome indexes lean mass *independent of BMI*. Without this, collider bias could arise from conditioning on BMI in the outcome but not the exposure.

**Proteins not on the UKB Olink Explore panel:** IGF1 (ligand) and CRP are not assayed. For these analytes, external pQTL sources (e.g., deCODE Genetics) would be needed; they are excluded from the primary MR.

### 8.3 Instrument selection

Two instrument strategies were applied per protein:

| Strategy | Description |
|----------|-------------|
| **Cis-only** | SNPs within ±1 Mb of the gene transcription start site (GRCh37), p < 5 × 10⁻⁸. Minimizes horizontal pleiotropy. |
| **All (cis + trans)** | Genome-wide significant SNPs (p < 5 × 10⁻⁸). Maximizes statistical power but may include pleiotropic instruments. |

If no cis instruments met p < 5 × 10⁻⁸, a relaxed threshold of p < 5 × 10⁻⁶ was applied (noted in results).

### 8.4 LD clumping

Instruments were clumped for linkage disequilibrium using PLINK 1.9 with the UKB genotype data as LD reference (random 10% subsample, ~49K individuals; r² < 0.001, window = 10,000 kb). Clumping was performed locally per chromosome to avoid API rate limits and ensure reproducibility. For cis-only instruments (single chromosome), clumping used the corresponding chromosome's BED file; for genome-wide instruments, clumping was performed per chromosome and index SNPs combined.

### 8.5 MR methods

| Method | Role |
|--------|------|
| **Inverse-variance weighted (IVW)** | Primary estimate (≥2 SNPs) |
| **Weighted median** | Robust to up to 50% invalid instruments |
| **MR-Egger** | Tests and corrects for directional pleiotropy (intercept test) |
| **Simple mode / Weighted mode** | Sensitivity; consistent under plurality valid assumption |
| **Wald ratio** | Used when only 1 instrument available |

### 8.6 Sensitivity analyses

- **Cochran's Q** for heterogeneity across instruments (IVW and MR-Egger)
- **MR-Egger intercept** for evidence of directional pleiotropy
- **Steiger directionality test** to confirm causal direction (protein → ALST, not reverse)
- **Bidirectional / reverse MR** (ALST → protein): genome-wide significant ALST instruments tested against each protein outcome to assess reverse causation
- **F-statistic** per instrument reported; instruments with F < 10 flagged as weak

### 8.7 Software

TwoSampleMR R package (version as installed); PLINK 1.9b7.7 for LD clumping; REGENIE for all GWAS.

---

## 9) Forward cis-only MR: protein pQTL → ALST (implementation)

**Job submitted:** 2026-04-28, Slurm job `38133028` (`mr_fwd_cis`, partition `short`, 6 h, 64 GB, 4 CPUs).

### 9.1 Design

Direction: **forward only** — genetically predicted circulating protein → ALST (BMI-adjusted).
Instrument restriction: **cis-only** (±1 Mb of gene TSS, GRCh37).

### 9.2 Proteins tested (7 pre-specified)

| Gene | Exposure column | Chromosome | TSS (GRCh37) |
|------|----------------|------------|---------------|
| ACAN | protein_x.12 | 15 | 89,346,171 |
| FGF21 | protein_x.1039 | 19 | 49,269,000 |
| GDF15 | protein_x.1137 | 19 | 18,478,891 |
| GHR | protein_x.1156 | 5 | 42,423,625 |
| IGFBP2 | protein_x.1344 | 2 | 217,497,595 |
| IGFBP3 | protein_x.1345 | 7 | 45,927,498 |
| LEP | protein_x.1572 | 7 | 127,881,331 |

### 9.3 Instrument selection parameters

| Parameter | Value |
|-----------|-------|
| Cis window | ±1 Mb of TSS |
| Primary p-threshold | 5 × 10⁻⁸ |
| Fallback p-threshold | 5 × 10⁻⁶ (if no cis SNPs at primary) |
| LD clumping r² | 0.001 |
| LD clumping window | 10,000 kb |
| Clumping method | `TwoSampleMR::clump_data` via OpenGWAS LD API (EUR) |
| Fallback if clump fails | Strongest-p single SNP |

### 9.4 Exposure and outcome GWAS

- **Exposure:** BMI-adjusted REGENIE pQTL GWAS per protein (Olink proteomics subsample), read from per-chromosome `.regenie` files under `/n/scratch/users/s/st320/regenie/{exposure}/full/step2/`.
- **Outcome:** BMI-adjusted REGENIE GWAS of ALST (hallmarks held-out sample, same path structure, phenotype `ALST`).

### 9.5 MR estimators and sensitivity

Executed via `run_mr_suite()` in `mr_alst_shared.R`:

| Analysis | Condition |
|----------|-----------|
| IVW (inverse-variance weighted) | ≥2 instruments (primary) |
| Weighted median | ≥2 instruments |
| MR-Egger (+ intercept) | ≥2 instruments |
| Simple mode / Weighted mode | ≥2 instruments |
| Wald ratio | 1 instrument |
| Cochran's Q (IVW + Egger) | ≥2 instruments |
| MR-Egger intercept (pleiotropy) | ≥2 instruments |
| Steiger directionality test | All |
| F-statistic per instrument | All (F = (β/SE)²) |

### 9.6 Harmonization

`TwoSampleMR::harmonise_data` with `action = 2` (attempt to infer forward strand for palindromic SNPs using allele frequency).

### 9.7 Output files

All written to `alst_paper/mr_protein_to_alst/forward_cis/`:

| File | Contents |
|------|----------|
| `mr_pqtl_alst_bmiadj_forward_cis_all_methods.csv` | Full MR results (all methods × all genes) |
| `mr_pqtl_alst_bmiadj_forward_cis_IVW_summary.csv` | IVW-only subset |
| `mr_pqtl_alst_bmiadj_forward_cis_heterogeneity.csv` | Cochran's Q |
| `mr_pqtl_alst_bmiadj_forward_cis_pleiotropy.csv` | MR-Egger intercept |
| `mr_pqtl_alst_bmiadj_forward_cis_steiger.csv` | Steiger directionality |
| `mr_pqtl_alst_bmiadj_forward_cis_instruments.csv` | Instrument-level data with F-stats |
| `mr_pqtl_alst_bmiadj_forward_cis_results.rds` | R binary of all-methods table |

### 9.8 LEP palindromic SNP rescue (sensitivity analyses)

The sole LEP cis instrument after clumping (`rs10487505`, C/G, EAF ≈ 0.504) is a **palindromic SNP with intermediate allele frequency**, dropped by the default `harmonise_data(action = 2)`. Three sensitivity analyses were run (Slurm job `38136265`):

| Analysis | Instrument source | Harmonize action | Rationale |
|----------|------------------|------------------|-----------|
| **A (primary)** | UKB Olink pQTL (same as other proteins) | `action = 1` (assume forward strand) | Both exposure and outcome GWAS are from the **same UKB imputation build** — no strand ambiguity exists. |
| **B (strict sensitivity)** | UKB Olink pQTL | `action = 3` (exclude all palindromic) | Most conservative; expected to yield **no valid instrument**. |
| **C (external replication)** | **deCODE SomaScan** Leptin pQTL (`8484_24_LEP`) | `action = 2` (default) | Independent Icelandic sample (N ≈ 35,652); deCODE cis window yields 28 significant SNPs including non-palindromic variants. Also run with `action = 1` as sub-sensitivity. |

Results in `forward_cis/LEP_rescue/`.

**Script:** `scripts/mr_forward_cis_LEP_rescue.R`, `scripts/submit_mr_forward_cis_LEP_rescue.sh`

### 9.9 Scripts

| Script | Role |
|--------|------|
| `scripts/submit_mr_forward_cis.sh` | Slurm driver (loads modules, sets `R_LIBS_USER`, calls R) |
| `scripts/mr_forward_cis_pqtl_alst.R` | Main loop: reads exposure + outcome, filters cis window, clumps, harmonizes, runs MR suite |
| `scripts/mr_alst_shared.R` | Shared config (protein table, cis coordinates, thresholds, `read_regenie`, `format_exp/out`, `openid_clump`, `run_mr_suite`, `save_mr_csvs`) |
| `scripts/mr_forward_cis_LEP_rescue.R` | LEP palindromic rescue: action=1, action=3, deCODE sensitivity |
| `scripts/submit_mr_forward_cis_LEP_rescue.sh` | Slurm driver for LEP rescue |

### 9.10 Authentication

OpenGWAS JWT (from <https://api.opengwas.io/>) is required at runtime for LD clumping via the IEU API. Passed via `OPENGWAS_JWT` environment variable (`sbatch --export=ALL`). Token is **not** stored in any script or committed to git.

### 9.11 Software environment

| Component | Version / path |
|-----------|---------------|
| R | 4.4.2 (`module load gcc/14.2.0 R/4.4.2`) |
| TwoSampleMR | As installed in `/n/groups/patel/R_libs` |
| data.table | As installed |
| R library paths | `/n/groups/patel/R_libs:/home/st320/R/x86_64-pc-linux-gnu-library/4.4` |

### 9.12 Slurm logs

- `mr_protein_to_alst/forward_cis/mr_forward_cis_38133028.out`
- `mr_protein_to_alst/forward_cis/mr_forward_cis_38133028.err`

---

## 10) Proteome-wide association study: ALST (full Olink panel)

### 10.1 Overview

We performed a **proteome-wide association study (PWAS)** of ALST across the **full UK Biobank Olink Explore panel (2,923 protein analytes)**, rather than restricting to the ~405-protein subset previously validated against cardiometabolic hallmarks and STEP 1/2 trial data. This maximises discovery power and avoids pre-filtering by a correlated phenotype (BMI/HbA1c validation status), which could miss proteins relevant to lean mass biology through non-metabolic pathways (e.g. muscle, bone, ECM).

### 10.2 Sample

UK Biobank participants with **Olink proteomics** measurements (N = 51,282 eligible; analytic N varies per protein due to missingness, range ~30,500–38,700). All glycemic strata pooled (normoglycemic, prediabetes, diabetes); prevalent diabetes cases with missing `GlycemicStatus` (~1,918 individuals with median HbA1c ~52 mmol/mol) are excluded by casewise deletion when `GlycemicStatus` enters the model.

### 10.3 Model

For each of 2,923 protein analytes:

```
ALST ~ I(scale(protein)) + covariates
```

where the covariate set is:

| Variable | Description |
|----------|-------------|
| `x.age` | Age at baseline |
| `x.sex` | Sex (binary) |
| `f.54.0.0` | Assessment centre (factor; ~20 levels) |
| `f.22009.0.1` – `f.22009.0.40` | Genetic principal components 1–40 |
| `x.738` | Average household income (UKB field 738) |
| **`BMI`** | Body mass index — conditions ALST on body size (ALST\|BMI estimand) |
| **`GlycemicStatus`** | Normoglycemic / Prediabetes / Diabetes (factor) — controls for confounding by diabetes status without blocking glycemic mediation pathways |

**Total covariates: 46** (44 from base adjustment set + BMI + GlycemicStatus).

### 10.4 Rationale for covariate choices

**BMI:** Included by design so that the estimand is protein–ALST association **conditional on body size**, consistent with the BMI-adjusted ALST GWAS used as the MR outcome.

**GlycemicStatus (factor):** Coarse adjustment for diabetes status. When pooling across glycemic strata, diabetic participants have both different circulating protein profiles and lower lean mass; `GlycemicStatus` removes this gross confounding. Unlike the stratum-specific analyses in the cardiometabolic hallmarks pipeline, ALST is analysed in a single pooled model with `GlycemicStatus` as a covariate.

**HbA1c (continuous) — excluded from primary model:** Continuous HbA1c adjustment was considered but excluded because (i) `GlycemicStatus` cleanly partitions glycemic status (all normoglycemic participants have HbA1c < 39 mmol/mol; no misclassification detected), and (ii) HbA1c is plausibly **on the causal pathway** between some proteins and lean mass (dysglycemia → catabolic state → muscle loss), meaning adjustment could induce **mediator bias** and create artificial discordance with STEP 2 (semaglutide-on-HbA1c) triangulation. A sensitivity analysis adjusting for continuous HbA1c in addition to `GlycemicStatus` is available as a robustness check.

### 10.5 Multiple testing

- **Bonferroni:** P < 0.05 / 2,923 = 1.71 × 10⁻⁵
- **Benjamini–Hochberg FDR:** Q < 0.05

### 10.6 Results summary

| Metric | Count |
|--------|-------|
| Proteins tested | 2,923 |
| FDR < 0.05 | 2,006 (68.6%) |
| Bonferroni < 0.05 | 1,511 (51.7%) |

### 10.7 Output

`alst_paper/results/ALST_PWAS_all_proteins_adj_BMI_GlycStatus.csv` — one row per model term × protein; protein-term rows include `FDR` and `Bonferroni` columns.

**Script:** `alst_paper/scripts/pwas_alst_all_proteins.R`

### 10.8 Triangulation with STEP 1/2

The ALST PWAS results are integrated with existing STEP 1 (BMI-focused) and STEP 2 (HbA1c-focused) trial protein-change data via quadrant concordance plots (Panel B: BMI / STEP 1; Panel C: HbA1c / STEP 2) and the nested funnel table framework (UKB reverse obs Bonferroni → STEP nominal P < 0.05 → MR → concordant direction).

**Figure:** `alst_paper/results/Fig_ALST_Quadrant_Stacked_v2.pdf` — Panel A: full-panel ALST volcano (2,923 proteins); Panels B/C: ALST β by concordance quadrant (STEP-validated proteins).

---

## 11) Mendelian randomization strategy: three-tier design

### 11.1 Overview

We employ a **three-tier MR design** to test whether genetically predicted circulating protein levels causally affect ALST, with increasing coverage at the cost of progressively relaxed estimand matching:

| Tier | Exposure instruments | Outcome | Sample overlap | BMI-adj on both arms | Coverage |
|------|---------------------|---------|----------------|---------------------|----------|
| **1. In-house matched (primary)** | UKB Olink **BMI-adjusted** cis-pQTL GWAS (REGENIE, proteomics-only subsample) | UKB ALST\|BMI GWAS (hallmarks held-out) | **Zero** (by design) | **Yes** | 7 proteins |
| **2. UKB-PPP published (broad screen)** | UKB-PPP ST10 cis-pQTLs (Sun et al. *Nature* 2023; **not** BMI-adjusted) | UKB ALST\|BMI GWAS (hallmarks held-out) | Partial (same biobank, non-overlapping subsample for outcome) | Exposure: no; Outcome: yes | ~1,202 ALST Bonferroni proteins |
| **3. deCODE external (true two-sample)** | deCODE Genetics Icelandic cohort cis-pQTLs | UKB ALST\|BMI GWAS (hallmarks held-out) | **Zero** (different cohort) | Exposure: no; Outcome: yes | Separate analysis |

### 11.2 Tier 1: In-house BMI-adjusted pQTL → ALST (7 proteins)

As described in **sections 8–9** above. Seven biology-driven proteins (ACAN, FGF21, GDF15, GHR, IGFBP2, IGFBP3, LEP) with **BMI-adjusted cis-pQTL** instruments from REGENIE in the Olink-only subsample. This tier has the cleanest estimand: genetic effect on protein **independent of BMI** → effect on ALST **independent of BMI**, with zero sample overlap.

MR methods: IVW or Wald ratio (primary), weighted median, MR-Egger, Steiger directionality, Cochran's Q, F-statistics. Reverse MR (ALST → protein) also performed.

### 11.3 Tier 2: UKB-PPP ST10 cis-pQTL → ALST (proteome-wide screen)

**Instruments:** Significant cis-pQTLs (P < 1.7 × 10⁻¹¹) from the UK Biobank Pharma Proteomics Project combined-cohort analysis (Sun et al. *Nature* 2023, Supplementary Table 10). These are **not** adjusted for BMI — the UKB-PPP GWAS used standard covariates without metabolic traits.

**Proteins tested:** 1,202 ALST Bonferroni-significant proteins (from section 10) that have at least one cis-pQTL with a valid rsID in ST10.

**Instrument characteristics:** ST10 reports one significant locus per protein for cis-pQTLs; 2,056 of 2,058 proteins have exactly **one** cis instrument. Therefore MR is predominantly **single-instrument Wald ratio** (β_outcome / β_exposure, SE via delta method). For the 2 proteins with 2 cis loci, IVW and sensitivity methods are applied.

**Diagnostics (single-instrument):**
- **F-statistic** (instrument strength): F = (β_exposure / SE_exposure)²; instruments with F < 10 flagged as weak
- **Steiger directionality test**: confirms correct causal direction (protein → ALST)
- **Concordance with observational PWAS**: sign and magnitude comparison between MR Wald estimate and ALST PWAS β

**Multiple testing:** Bonferroni and BH-FDR applied across all Wald/IVW results within tier 2.

**Harmonisation:** `TwoSampleMR::harmonise_data` with `action = 2`. ST10 reports alleles on GRCh37 coordinates; ALST REGENIE output uses rsIDs from the same UKB imputation, ensuring consistent build.

**Estimand mismatch caveat:** The exposure pQTL is unadjusted (marginal genetic effect on protein), while the outcome GWAS conditions on BMI. For cis-only instruments, this mismatch is expected to be minor: cis-pQTLs are strong local regulatory variants whose effect on BMI (if any) is mediated **through** the protein rather than via pleiotropic pathways. This assumption is empirically validated in **tier 1 vs tier 2 comparison** (section 11.5).

**Output:** `alst_paper/results/mr_st10_cis_to_alst/`

**Script:** `alst_paper/scripts/mr_st10_cis_to_alst.R`

### 11.4 Tier 3: deCODE external cis-pQTL → ALST (true two-sample)

**Instruments:** Cis-pQTLs from the deCODE Genetics proteogenomics study (Ferkingstad et al. *Nature Genetics* 2021) in the Icelandic population (N ≈ 35,000; SomaScan platform). This provides a **true two-sample** design with **zero sample overlap** between exposure (Iceland) and outcome (UK Biobank) — different cohort, different country, different proteomic platform (SomaScan vs Olink).

**Cis-pQTL extraction:** deCODE provides full genome-wide summary statistics per protein. Cis instruments are defined as genome-wide significant (P < 5 × 10⁻⁸) SNPs within ±1 Mb of the gene transcription start site (TSS), using GENCODE v44 GRCh38 protein-coding gene coordinates. Where no P < 5 × 10⁻⁸ cis hits exist, a relaxed threshold (P < 5 × 10⁻⁶) is applied as fallback.

**Genome build handling:** deCODE summary statistics use GRCh38 coordinates; ALST REGENIE GWAS uses GRCh37. Matching between exposure and outcome is performed on **rsID** (build-independent), avoiding any need for liftover.

**LD pruning:** Distance-based pruning (500 kb windows, retaining the strongest-p SNP per window) is used instead of LD-reference clumping, which is appropriate for cis-only instruments within a single gene region.

**Proteins tested:** ~1,001 ALST Bonferroni-significant proteins that have a matching deCODE SomaScan file and GENCODE gene position entry.

**Gene name mapping:** Olink protein names (from UK Biobank coding 143) are matched to deCODE filenames by HGNC gene symbol. deCODE filenames encode gene symbols in the third underscore-delimited field (e.g., `Proteomics_SMP_PC0_8484_24_LEP_Leptin_10032022.txt.gz` → `LEP`).

**Instrument characteristics:** Because deCODE provides full summary statistics (not pre-filtered loci), many proteins yield **multiple independent cis instruments** after pruning. Proteins with ≥2 instruments get IVW, weighted median, and MR-Egger in addition to Wald ratio. Single-instrument proteins use Wald ratio only.

**Diagnostics:** Same as tier 2 — F-statistics, Steiger directionality, Cochran's Q and MR-Egger intercept for multi-SNP proteins.

**Multiple testing:** Bonferroni and BH-FDR applied across all primary MR results (Wald ratio for single-instrument, IVW for multi-instrument).

**Estimand mismatch caveat:** Same as tier 2 — deCODE pQTLs are unadjusted (marginal), while the ALST outcome GWAS conditions on BMI. For cis instruments, this is expected to be minor (see section 11.5).

**Cross-platform note:** deCODE uses SomaScan aptamer-based proteomics while UK Biobank ALST PWAS uses Olink proximity extension assay. Concordance of MR results across platforms strengthens causal inference by ruling out platform-specific measurement artefacts.

**Parallelisation:** SLURM array job (20 chunks) to handle I/O-intensive decompression of individual deCODE per-protein genome-wide files (~33M variants each). Results merged with final multiple-testing correction applied post-merge.

**Rationale:** Complements tiers 1 and 2 by (a) eliminating any residual within-UKB sample structure concerns, (b) providing cross-platform (SomaScan vs Olink) validation, (c) removing winner's curse from shared genotyping/imputation pipelines, and (d) often providing multiple independent cis instruments per protein enabling full sensitivity analysis suite.

**Output:** `alst_paper/results/mr_decode_cis_to_alst/`

**Scripts:** `alst_paper/scripts/mr_decode_cis_to_alst.R`, `alst_paper/scripts/merge_decode_mr_chunks.R`

### 11.5 Validation: ST10 vs in-house BMI-adjusted instruments (7-protein comparison)

For the 7 proteins with **both** in-house BMI-adjusted pQTL GWAS (tier 1) **and** UKB-PPP ST10 cis instruments (tier 2), we compare MR estimates head-to-head:

- **Same outcome GWAS** (BMI-adjusted ALST, hallmarks held-out) used for both
- **Different exposure instruments:** in-house BMI-adjusted cis-pQTL vs ST10 unadjusted cis-pQTL

Concordance between tier 1 and tier 2 MR estimates (direction, magnitude, significance) for these 7 proteins validates the use of unadjusted ST10 instruments for the remaining ~1,195 proteins where in-house BMI-adjusted pQTL GWAS is not available. Discordance would indicate that BMI adjustment of the exposure GWAS materially affects the MR estimand for specific proteins, which would be noted and discussed.

---

## 12) Sensitivity analysis: unadjusted ALST GWAS (no BMI covariate)

### 12.1 Rationale

The primary ALST GWAS conditions on BMI in the REGENIE covariate file, yielding genetic associations with lean mass **independent of body size** — the relevant estimand for the sarcopenia / body composition question. However, conditioning on a heritable post-exposure variable (BMI) in the outcome GWAS can introduce **collider bias**: if unmeasured confounders jointly influence BMI and ALST, adjusting for BMI may open spurious backdoor paths, potentially biasing MR estimates for proteins whose effect on lean mass operates partly or wholly through body size.

To evaluate this concern, we repeated the full ALST GWAS without BMI among the covariates. All other covariates (age, sex, assessment centre, 40 genetic principal components, Townsend deprivation index) are retained. The unadjusted GWAS estimates the **marginal** genetic association with lean mass.

### 12.2 Design

| Parameter | Primary (BMI-adjusted) | Sensitivity (unadjusted) |
|-----------|------------------------|--------------------------|
| Outcome | ALST \| BMI | ALST (marginal) |
| Covariates | age, sex, centre, PCs 1–40, income, **BMI** | age, sex, centre, PCs 1–40, income |
| Sample | Full stratum, hallmarks held-out | Same |
| Software | REGENIE (same version and parameters) | Same |
| Output path | `/n/scratch/users/s/st320/regenie/ALST/full/step2/` | `/n/scratch/users/s/st320/regenie_ALST_noBMIadj/ALST/full/step2/` |

Input files (pheno.txt, covar.txt) are written to a **separate tree** (`inputs_ALST_noBMIadj/`) so the primary BMI-adjusted inputs are never modified. The covariate file differs only in the absence of the BMI column.

### 12.3 Implementation

**Script:** `scripts/submit_regenie_alst_full_noBMIadj.sh`

Environment variables controlling the sensitivity run:

- `ALST_SKIP_BMI_COVAR=1` — instructs `generate_inputs.R` to omit BMI from ALST covariates
- `REGENIE_INPUT_OUTPUT_BASE` — routes generated inputs to the separate tree
- `REGENIE_INPUT_ROOT` / `REGENIE_OUTPUT_ROOT` — routes REGENIE I/O to separate paths

Resume without wiping scratch:

```
sbatch --export=ALL,REGENIE_RESUME_ALST_NOBMI=1 scripts/submit_regenie_alst_full_noBMIadj.sh
```

### 12.4 Planned comparisons

Once the unadjusted ALST GWAS completes, MR will be re-run for the **38 proteins replicated across both ST10 and deCODE platforms** (FDR < 0.05 in both). Concordance will be evaluated on:

1. **Direction of effect:** Do the same proteins show causal effects in the same direction with and without BMI adjustment?
2. **Magnitude:** Are effect sizes materially altered by removing BMI from the outcome?
3. **Significance ranking:** Do the top hits remain significant, or do new proteins emerge / existing ones disappear?

If results are **concordant** (same direction, similar magnitude, overlapping confidence intervals), this confirms that collider bias from BMI adjustment is not driving the primary findings, and the BMI-adjusted estimand is preferred for interpretability. If specific proteins show **discordance**, this indicates that their causal effect on lean mass operates primarily through body size (BMI-mediated path), which is itself biologically informative and will be noted in the discussion.

### 12.5 Manuscript reporting

The primary analysis uses the BMI-adjusted ALST GWAS throughout; unadjusted results are reported in the supplementary materials as a sensitivity analysis. A concordance table (Supplementary Table X) will list the 38 replicated proteins with MR estimates from both outcome definitions side by side.

---

## 13) Checklist before locking Methods

- [ ] Final *N* and case mix (e.g. diabetes stratum) for the **exact** files used in the paper
- [ ] REGENIE version and UKB data release
- [ ] List of all covariates in `covar.txt` for ALST
- [ ] Confirmation that BMI was present and included for the **BMI‑adjusted** GWAS
- [ ] Path or accession of **released** ALST summary statistics (if public)
- [ ] Crosswalk to `STEP3_MR_PRESPEC.md` outcome (same covariate scheme / sample definition)
- [ ] Confirm zero EID overlap between pQTL (proteins_only) and ALST (hallmarks_heldout) samples
- [ ] Report exact *N* per protein pQTL GWAS and ALST GWAS
- [ ] F-statistics for all instruments (table in supplement)
- [ ] State genome build (GRCh37) and ensure harmonization consistency
- [ ] TwoSampleMR package version
- [ ] ALST PWAS: confirm N per protein, covariate set, Bonferroni/FDR thresholds
- [ ] ALST PWAS: sensitivity analysis with continuous HbA1c (supplement)
- [ ] Tier 2 MR: cite Sun et al. Nature 2023 ST10; note estimand mismatch caveat
- [ ] Tier 1 vs Tier 2 validation: 7-protein head-to-head comparison table
- [ ] Tier 3 MR (deCODE): confirm instrument source and mapping
- [ ] Triangulation: ALST-specific funnel table (ALST Bonf → STEP gate → MR → concordant)
- [ ] Sensitivity: unadjusted ALST GWAS completed; MR re-run for 38 replicated proteins
- [ ] Sensitivity: concordance table (BMI-adj vs unadjusted MR) in supplement

---

*End. Edit bracketed and fill items before submission; keep implementation paths in supplement if journal allows.*
