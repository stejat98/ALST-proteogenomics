# Methods

## Study population

All analyses used data from the UK Biobank, a population-based prospective cohort study of approximately 500,000 adults aged 40–69 years at recruitment across 22 assessment centres in the United Kingdom. Ethical approval was obtained from the North West Multi-Centre Research Ethics Committee (reference 11/NW/0382) and all participants provided written informed consent. This study was conducted under UK Biobank application [number].

## Proteomic measurements

Circulating plasma protein levels were measured using the Olink Explore 3072 proximity extension assay platform in a random subset of approximately 54,000 UK Biobank participants (UK Biobank Pharma Proteomics Project; UKB-PPP). After quality control, 2,923 protein analytes were available for analysis. Protein levels are expressed as Normalised Protein eXpression (NPX) values on a log2 scale.

## Appendicular lean soft tissue (ALST) phenotype

Appendicular lean soft tissue (ALST, kg) was derived from dual-energy X-ray absorptiometry (DEXA) measurements of predicted appendicular fat-free mass (UK Biobank Field 23129) using the formula:

ALST = 0.958 × Field 23129 − 0.166 × sex − 0.308

where sex is coded as 0 (female) and 1 (male). Field 23129 was obtained from the UK Biobank baseline assessment data resource (ukb34521). Participants with missing DEXA measurements were excluded.

## Split-sample design

To support two-sample Mendelian randomization with zero sample overlap, the UK Biobank was partitioned into two non-overlapping subsets:

- **Proteomics subsample** (N ≈ 47,000–48,000 per protein): participants with Olink proteomics measurements, used for (i) the proteome-wide association study (PWAS) and (ii) protein quantitative trait locus (pQTL) genome-wide association studies.
- **Held-out subsample** (N ≈ 412,000): all remaining UK Biobank participants not in the proteomics subsample, used for genome-wide association analysis of ALST.

Participant overlap between subsamples was programmatically verified to be zero (enforced via exclusive EID list membership in all analysis scripts).

## Proteome-wide association study (PWAS)

For each of 2,923 Olink protein analytes, we fit a linear regression model:

ALST ~ I(scale(protein)) + covariates

in the Olink proteomics subsample. The covariate adjustment set comprised: age at baseline, sex, UK Biobank assessment centre (categorical, ~22 levels), genetic principal components 1–40, average household income (UK Biobank Field 738), body mass index (BMI), and glycaemic status (normoglycemic/prediabetes/diabetes, categorical). The inclusion of BMI conditions the protein–ALST association on body size, yielding the estimand: protein effect on lean mass independent of overall adiposity. Glycaemic status was included to adjust for gross confounding by diabetes status without blocking glycaemia-mediated pathways.

Multiple testing was controlled using Bonferroni correction (P < 0.05/2,923 = 1.71 × 10⁻⁵) and Benjamini–Hochberg false discovery rate (FDR < 0.05). Analytic sample sizes ranged from approximately 30,500 to 38,700 per protein depending on missingness.

## Genome-wide association analysis

### ALST GWAS (held-out subsample)

Genome-wide association analysis of ALST was performed using REGENIE (v4.1.2) in the held-out (non-proteomics) subsample under the full analytic stratum. The covariate model included age, sex, assessment centre, genetic principal components 1–40, household income, and BMI (to yield genetic associations with ALST conditional on body size, consistent with the PWAS estimand).

REGENIE was run in two steps:
- **Step 1** (null model): ridge regression on chromosome 22 non-imputed genotypes (block size 1,000; `--lowmem` enabled) to obtain whole-genome predictions.
- **Step 2** (association testing): additive model testing across chromosomes 1–22 using imputed genotypes in PLINK BED format (block size 400; 8 threads). Variants with minor allele count (MAC) < 5 were excluded.

The resulting per-chromosome association files were concatenated and sorted by chromosome and genomic position. The genome build is GRCh37/hg19 (UK Biobank imputation v3).

### Protein pQTL GWAS (proteomics subsample)

For 7 pre-specified proteins (ACAN, FGF21, GDF15, GHR, IGFBP2, IGFBP3, LEP), genome-wide association analyses were performed in the Olink proteomics subsample using REGENIE with the same covariate set as the ALST GWAS (including BMI). This BMI-adjusted pQTL design ensures the MR estimand is internally consistent: the genetic instrument indexes protein variation independent of BMI, and the outcome indexes lean mass independent of BMI.

### Sensitivity: unadjusted ALST GWAS

As a sensitivity analysis for potential collider bias from BMI conditioning, a parallel ALST GWAS was conducted without BMI in the covariate set (all other covariates retained). MR was re-run using this unadjusted outcome for the subset of replicated proteins to assess concordance.

## Mendelian randomization

### Three-tier instrument design

We employed a three-tier MR framework with progressively broader protein coverage:

**Tier 1 — In-house BMI-adjusted pQTLs (primary; 7 proteins).** Cis-pQTL instruments (±1 Mb of transcription start site; P < 5 × 10⁻⁸; relaxed to P < 5 × 10⁻⁶ if no instruments met the primary threshold) from BMI-adjusted REGENIE GWAS in the UKB Olink proteomics subsample. Outcome: BMI-adjusted ALST GWAS in the held-out subsample. Zero sample overlap by design.

**Tier 2 — UKB-PPP published cis-pQTLs (proteome-wide screen; ~1,202 proteins).** Significant cis-pQTLs (P < 1.7 × 10⁻¹¹) from the UK Biobank Pharma Proteomics Project (Sun et al. *Nature* 2023, Supplementary Table 10). These instruments are not BMI-adjusted. Only ALST Bonferroni-significant proteins from the PWAS (1,511 proteins) with at least one ST10 cis-pQTL were tested, yielding ~1,202 proteins. The majority of proteins had a single cis instrument (Wald ratio); proteins with 2 instruments received IVW and sensitivity methods.

**Tier 3 — deCODE external cis-pQTLs (true two-sample; ~1,001 proteins).** Cis-pQTLs from the deCODE Genetics Icelandic proteogenomics study (Ferkingstad et al. *Nature Genetics* 2021; SomaScan platform; N ≈ 35,000). This provides zero sample overlap (different cohort, country, and proteomic platform). Cis instruments were defined as genome-wide significant (P < 5 × 10⁻⁸; fallback P < 5 × 10⁻⁶) SNPs within ±1 Mb of the gene transcription start site (GENCODE v44, GRCh38). Matching between exposure (GRCh38) and outcome (GRCh37) was performed on rsID. Distance-based pruning (500 kb windows, retaining the strongest-P SNP per window) was applied.

### Instrument clumping

For tier 1, instruments were clumped for linkage disequilibrium using the TwoSampleMR package (OpenGWAS EUR LD reference; r² < 0.001, window = 10,000 kb). When API-based clumping failed, the single strongest-P SNP was retained. For tier 3, distance-based pruning (500 kb) was used to avoid API dependency.

### Harmonisation

Exposure and outcome alleles were harmonised using `TwoSampleMR::harmonise_data` with `action = 2` (attempt to infer forward strand for palindromic SNPs using allele frequency). Palindromic SNPs with intermediate allele frequency (0.42–0.58) were excluded under action 2; for the LEP locus (sole instrument rs10487505, C/G, EAF ≈ 0.504), a pre-specified rescue analysis using action 1 (assume forward strand; justified because both exposure and outcome derive from the same UKB imputation build) and an external deCODE replication were performed.

### MR estimators

| Method | Application |
|--------|-------------|
| Inverse-variance weighted (IVW) | Primary estimate (≥2 instruments) |
| Wald ratio | Primary estimate (1 instrument) |
| Weighted median | Sensitivity; robust to up to 50% invalid instruments |
| MR-Egger | Sensitivity; intercept test for directional pleiotropy |
| Simple mode / Weighted mode | Sensitivity; consistent under plurality valid assumption |

### Sensitivity and diagnostics

- **F-statistic** per instrument: F = (β_exposure / SE_exposure)²; instruments with F < 10 flagged as weak.
- **Cochran's Q** for heterogeneity across instruments (IVW and MR-Egger).
- **MR-Egger intercept** for directional pleiotropy.
- **Steiger directionality test** to confirm correct causal direction (protein → ALST).
- **Reverse MR** (ALST → protein): genome-wide significant ALST instruments tested against each protein as outcome, to assess reverse causation.

### Multiple testing

Within each tier, P-values were corrected using Bonferroni and Benjamini–Hochberg FDR across all proteins tested. Tier 2: correction across ~1,202 proteins. Tier 3: correction across ~1,001 proteins (applied after merging all parallelised chunks).

### Tier 1 vs Tier 2 validation

For the 7 proteins with both in-house BMI-adjusted (tier 1) and UKB-PPP ST10 unadjusted (tier 2) instruments, MR estimates were compared head-to-head (same outcome GWAS) to validate the use of unadjusted cis-pQTL instruments for the remaining proteome-wide screen. Concordance in direction, magnitude, and significance between tiers supports the assumption that BMI adjustment of cis instruments is not material for local regulatory variants.

## Master evidence table and concordance criteria

Protein-level evidence was integrated across five streams: (1) PWAS (observational, BMI-adjusted); (2) UKB-PPP ST10 cis-MR; (3) deCODE cis-MR; (4) STEP 1 semaglutide trial protein changes (non-T2D subgroup); (5) STEP 2 semaglutide trial protein changes.

Concordance definitions:
- **MR concordant:** direction of MR effect agrees between UKB-PPP ST10 and deCODE instruments.
- **Triple concordant:** MR concordant AND PWAS direction agrees with both MR estimates.
- **STEP concordant:** semaglutide trial protein change is nominally significant (P < 0.05) AND in the direction expected to improve lean mass (opposite to the PWAS-harmful direction).
- **Quadruple concordant:** triple concordant AND STEP concordant AND all individual streams reach their respective significance thresholds (PWAS Bonferroni < 0.05; ST10 FDR < 0.05; deCODE FDR < 0.05; STEP P < 0.05).

## Semaglutide trial integration (STEP 1 and STEP 2)

Protein-level fold-changes from the STEP 1 (semaglutide 2.4 mg vs placebo in adults with obesity without T2D) and STEP 2 (semaglutide in adults with T2D) trials were obtained from published trial proteomics data. For each ALST-associated protein, the trial effect size (log2 fold-change), standard error, and P-value were extracted and merged on gene name.

Proteins were classified as **semaglutide-aggravated** if: (a) the protein has a harmful observational association with ALST (negative PWAS β: higher protein → lower lean mass), AND (b) semaglutide raises that protein (positive trial β); or conversely, (c) the protein has a beneficial association with ALST (positive PWAS β), AND (d) semaglutide lowers that protein. These proteins represent potential mediators of lean mass loss during GLP-1RA-induced weight loss — clinically relevant because sarcopenia during pharmacotherapy is a known concern.

## DrugBank pharmacologic target screening

To identify existing approved therapeutics targeting ALST-causal proteins, we queried the full DrugBank database (XML, 73,687 drug entries) for drugs targeting PROC and ITIH3 by gene name across all interaction categories (targets, enzymes, carriers, transporters). Drug–gene pairs were annotated with pharmacologic action (inhibitor, activator, agonist, antagonist, binder, substrate, unknown), approval status, and therapeutic indication. Oncology agents were flagged and excluded from the primary repurposing assessment.

Directional concordance was assessed: because semaglutide raises PROC and ITIH3 levels (aggravating lean mass loss), a directionally appropriate therapeutic would be an inhibitor or functional suppressor of these proteins.

## Clinical endpoint Mendelian randomization

To test whether ALST-causal proteins also influence downstream clinical endpoints, we performed MR using the same cis-pQTL instruments (from triple-concordant proteins) against external outcome GWAS from FinnGen (R10+):

- Osteoporosis (finn-b-M13_OSTEOPOROSIS)
- Type 2 diabetes (finn-b-E4_DM2)

These analyses use summary statistics from the Finnish population with zero sample overlap with UK Biobank instruments. MR methods and sensitivity analyses were identical to those described above.

## Software

All genome-wide association analyses were performed using REGENIE v4.1.2. Mendelian randomization analyses used the TwoSampleMR R package. Statistical analyses were conducted in R (v4.4.2) with data.table for data manipulation. LD clumping used PLINK 1.9b7.7 (local UKB reference) or the OpenGWAS EUR LD panel. Computations were performed on the Harvard FAS Research Computing cluster (SLURM scheduler).

## Data and code availability

UK Biobank data are available to approved researchers via the UK Biobank Access Management System (https://www.ukbiobank.ac.uk). ALST GWAS summary statistics, the master evidence table, and analysis code are available at [repository URL]. deCODE pQTL summary statistics are available from https://www.decode.com/summarydata/. UKB-PPP cis-pQTLs are from Sun et al. *Nature* 2023 Supplementary Table 10. FinnGen summary statistics are available from https://www.finngen.fi/en/access_results.
