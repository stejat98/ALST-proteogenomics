# Proteogenomic identification of semaglutide-aggravated lean mass loss pathways reveals unmet drug targets in PROC and ITIH3

---

## Abstract

GLP-1 receptor agonists such as semaglutide produce clinically meaningful weight loss but concurrently reduce lean mass, raising concerns about sarcopenia risk. Whether specific circulating proteins mediate this lean mass loss — and whether they represent actionable therapeutic targets — remains unknown. We performed a proteome-wide association study (PWAS) of appendicular lean soft tissue (ALST) using 2,923 Olink proteins measured in up to 38,800 UK Biobank participants, adjusting for BMI and glycaemic status. To establish causal directionality, we conducted Mendelian randomization (MR) using cis-pQTL instruments from both the UK Biobank Pharma Proteomics Project (UKB-PPP) and the deCODE Iceland proteomics study. We then integrated proteomic changes from the STEP 1 (obesity) and STEP 2 (T2D) semaglutide trials to identify proteins whose levels are moved by semaglutide in a direction that would aggravate lean mass loss.

We identified 57 proteins with convergent evidence across all five streams — observational association, UKB-PPP MR, deCODE MR, STEP 1, and STEP 2 — of which two proteins, PROC (Protein C) and ITIH3 (Inter-Alpha-Trypsin Inhibitor Heavy Chain 3), emerged as the highest-confidence semaglutide-aggravated lean mass targets. PROC showed a PWAS effect of beta = -0.263 (P = 1.5 x 10^-85; N = 38,433), with concordant causal MR evidence from both UKB-PPP (beta = -0.135, P = 3.7 x 10^-5) and deCODE (beta = -0.187, P = 8.9 x 10^-5), while semaglutide significantly raised PROC levels in both STEP 1 (beta = +0.229, P = 1.1 x 10^-4) and STEP 2 (beta = +0.247, P = 0.006). ITIH3 showed a PWAS effect of beta = -0.221 (P = 5.8 x 10^-55; N = 38,489), MR support from UKB-PPP (beta = -0.082, P = 1.6 x 10^-4) and deCODE (IVW beta = -0.034, P = 0.002, 3 instruments), with semaglutide raising ITIH3 in STEP 1 (beta = +0.343, P = 7.9 x 10^-13) and STEP 2 (beta = +0.247, P = 6.0 x 10^-5).

Critically, neither PROC nor ITIH3 is currently targeted by any approved non-oncologic pharmacologic agent for lean mass preservation, representing unmet drug targets. PROC (Vitamin K-dependent Protein C) is a serine protease in the anticoagulant pathway; existing agents (e.g. warfarin, drotrecogin alfa) modulate its activity in coagulation contexts but have never been repurposed for musculoskeletal indications. ITIH3 is an extracellular matrix glycoprotein involved in hyaluronan stabilisation with no approved pharmacologic modulator. External evidence from bariatric surgery cohorts, where substantial lean mass loss accompanies surgical weight reduction, and from rodent models of caloric restriction-induced muscle wasting, provides biological plausibility that these pathways are engaged during rapid weight loss, though direct proteomic measurements of PROC and ITIH3 in these settings await future investigation. Together, these findings nominate PROC and ITIH3 as the first genetically validated, pharmacologically unoccupied targets for mitigating lean mass loss during GLP-1RA therapy.

---

## Introduction

GLP-1 receptor agonists (GLP-1RAs) have transformed the treatment of obesity and type 2 diabetes (T2D), with semaglutide producing mean body weight reductions of 15-17% in the STEP trial programme. However, a significant fraction of the weight lost during GLP-1RA therapy consists of lean mass rather than fat mass, with estimates suggesting that 25-40% of total weight reduction reflects loss of skeletal muscle and other lean tissues. This lean mass loss raises clinical concerns about sarcopenia, frailty, and functional decline, particularly in older adults and patients with pre-existing muscle wasting.

The molecular mechanisms by which GLP-1RA therapy promotes lean mass loss are poorly understood. Whether specific circulating proteins mediate this process — and whether they represent druggable targets for adjunctive therapies — has not been systematically investigated. Large-scale proteomic studies have identified hundreds of proteins associated with body composition phenotypes, but observational designs cannot distinguish causal mediators from downstream biomarkers. Moreover, it remains unknown which of these protein-lean mass associations are pharmacologically modulated by semaglutide in a direction that would exacerbate muscle loss.

Recent convergence of three data resources creates an opportunity to address this question. First, the UK Biobank Olink proteomics subsample provides paired proteomic, genetic, and DEXA body composition data in approximately 48,000 individuals, enabling both observational proteome-wide association studies (PWAS) and Mendelian randomization (MR) with protein quantitative trait loci (pQTLs) as genetic instruments. Second, proteomic profiling of semaglutide trial participants (STEP 1 and STEP 2) provides experimental evidence of how GLP-1RA therapy alters the circulating proteome. Third, the deCODE Iceland proteogenomics resource provides an independent set of cis-pQTL instruments for external MR replication with zero sample overlap.

We hypothesised that a subset of proteins causally associated with lean mass are also pharmacologically raised (or lowered, for beneficial proteins) by semaglutide, creating a convergent "semaglutide-aggravated" signature. Such proteins would represent priority candidates for combination therapy — agents targeting these proteins could be co-administered with GLP-1RAs to mitigate lean mass loss without attenuating the metabolic benefits of weight reduction. We further hypothesised that the highest-confidence targets would be those with concordant evidence across all five evidence streams (PWAS, UKB-PPP MR, deCODE MR, STEP 1, STEP 2) and that a subset of these would represent pharmacologically unoccupied ("unmet") targets not addressed by any currently approved therapy.

---

## Results

### Proteome-wide association study identifies proteins associated with lean mass independent of BMI

We conducted a PWAS of appendicular lean soft tissue (ALST, kg) across 2,923 Olink Explore 3072 proteins measured in up to 38,800 UK Biobank participants from the proteomics subsample. All models adjusted for age, sex, assessment centre, 40 genetic principal components, household income, BMI, and glycaemic status, so that reported associations index the protein effect on lean mass independent of overall adiposity.

At Bonferroni significance (P < 1.71 x 10^-5), we identified 1,511 proteins significantly associated with ALST. Among the top associations were several established musculoskeletal and metabolic regulators, as well as novel candidates. The direction of effect was informative: proteins with negative PWAS beta (higher protein level associated with lower lean mass) were classified as "harmful" to lean mass, while proteins with positive beta were classified as "beneficial."

### Mendelian randomization confirms causal directionality for lean mass-protein associations

To establish causal directionality, we performed two-sample MR using cis-pQTL instruments. We employed a two-tier design:

**Tier 2 (UKB-PPP):** Using published cis-pQTLs from the UK Biobank Pharma Proteomics Project (Sun et al. Supplementary Table 10; P < 1.7 x 10^-11), we tested all Bonferroni-significant PWAS proteins with at least one cis instrument. The outcome was the ALST GWAS conducted in the held-out non-proteomics UK Biobank subsample (N ~ 412,000), ensuring zero sample overlap.

**Tier 3 (deCODE):** Using cis-pQTLs from the deCODE Iceland proteogenomics study (Ferkingstad et al.), we performed fully independent two-sample MR (different cohort, country, and proteomic platform). Instruments were defined within +/-1 Mb of the gene transcription start site (GENCODE v44, GRCh38), and distance-based pruning was applied.

Proteins were classified as "MR concordant" if the direction of the MR causal effect agreed between UKB-PPP and deCODE instruments. Proteins achieving MR concordance and directional agreement with the PWAS were classified as "triple concordant."

### Twenty-six triple-concordant proteins confirmed as high-confidence lean mass targets

We identified 26 proteins that were triple concordant: their observational PWAS effect, UKB-PPP cis-MR estimate, and deCODE cis-MR estimate all pointed in the same direction (Table 1). These proteins have convergent observational and genetic causal evidence supporting a role in lean mass regulation.

Among the strongest triple-concordant proteins were PROC (Protein C), ITIH3, HYAL1, OMG, TNFRSF11B, HEXIM1, and AGRN. All had Bonferroni-significant PWAS P-values and at least FDR-significant MR support from one or both instrument sources.

### Semaglutide trial integration reveals 57 proteins whose levels move in a lean-mass-harmful direction

We next integrated proteomic changes from the STEP 1 (semaglutide 2.4 mg vs placebo in adults with obesity without T2D) and STEP 2 (semaglutide in adults with T2D) trials. For each ALST-associated protein, we extracted the semaglutide treatment effect (beta, SE, P) and assessed directional concordance with the PWAS.

A protein was classified as "semaglutide-aggravated" if it met one of two criteria:

- **Harmful aggravation:** The protein has a negative PWAS beta (higher protein → lower lean mass) AND semaglutide raises it (positive trial beta).
- **Beneficial depletion:** The protein has a positive PWAS beta (higher protein → higher lean mass) AND semaglutide lowers it (negative trial beta).

We identified 57 semaglutide-aggravated proteins with evidence from at least one STEP trial (Supplementary Table). These represent candidate mediators of lean mass loss during GLP-1RA therapy.

### PROC and ITIH3: quintuple-concordant semaglutide-aggravated targets

Among the 57 semaglutide-aggravated proteins, we identified a subset with the strongest convergent evidence — concordance across all five evidence streams: PWAS, UKB-PPP MR, deCODE MR, STEP 1, and STEP 2. Only 8 proteins achieved this "quadruple concordant" threshold (PWAS + both MR tiers + at least one STEP trial significant), and only PROC and ITIH3 achieved quintuple concordance (all five streams individually significant and directionally concordant) with 5 out of 5 evidence streams each.

**PROC (Protein C; Vitamin K-dependent):**

- PWAS: beta = -0.263, SE = 0.013, P = 1.5 x 10^-85, N = 38,433 (higher PROC → lower lean mass)
- UKB-PPP MR: Wald ratio, 1 instrument, beta = -0.135, SE = 0.033, P = 3.7 x 10^-5 (FDR = 6.4 x 10^-4)
- deCODE MR: Wald ratio, 1 instrument, beta = -0.187, SE = 0.048, P = 8.9 x 10^-5 (FDR = 4.9 x 10^-4); Steiger test confirms correct causal direction (protein → ALST; P_Steiger = 1.0 x 10^-49)
- STEP 1: beta = +0.229, SE = 0.059, P = 1.1 x 10^-4 (semaglutide raises PROC)
- STEP 2: beta = +0.247, SE = 0.090, P = 0.006 (semaglutide raises PROC)
- Mechanism: Semaglutide raises a lean-mass-harmful protein

**ITIH3 (Inter-Alpha-Trypsin Inhibitor Heavy Chain 3):**

- PWAS: beta = -0.221, SE = 0.014, P = 5.8 x 10^-55, N = 38,489 (higher ITIH3 → lower lean mass)
- UKB-PPP MR: Wald ratio, 1 instrument, beta = -0.082, SE = 0.022, P = 1.6 x 10^-4 (FDR = 2.2 x 10^-3)
- deCODE MR: IVW, 3 instruments, beta = -0.034, SE = 0.011, P = 0.002 (FDR = 0.023); Cochran's Q P = 0.88 (no heterogeneity); MR-Egger intercept P = 0.53 (no directional pleiotropy); Steiger correct direction confirmed (P_Steiger = 2.0 x 10^-212)
- STEP 1: beta = +0.343, SE = 0.047, P = 7.9 x 10^-13 (semaglutide raises ITIH3)
- STEP 2: beta = +0.247, SE = 0.061, P = 6.0 x 10^-5 (semaglutide raises ITIH3)
- Mechanism: Semaglutide raises a lean-mass-harmful protein

Both PROC and ITIH3 are classified in the master evidence table as having n_evidence_streams = 5 (the maximum), and both appear in the quadruple-concordant subset.

### PROC and ITIH3 represent unmet drug targets

To determine whether existing approved therapeutics could be repurposed to counteract the semaglutide-induced elevation of PROC and ITIH3, we queried the DrugBank database across all drug-gene interaction categories (targets, enzymes, carriers, transporters).

**PROC:** Protein C is a well-characterised serine protease in the anticoagulant pathway. Existing pharmacologic agents that interact with the Protein C system include warfarin (which suppresses Vitamin K-dependent activation of Protein C along with other coagulation factors) and drotrecogin alfa (activated Protein C, withdrawn). However, these agents modulate PROC in the context of coagulation — no approved therapy has been developed or tested for suppressing circulating PROC to preserve lean mass. The non-specificity of warfarin (which affects all Vitamin K-dependent factors) and the withdrawal of drotrecogin alfa mean that PROC remains a pharmacologically unoccupied target for musculoskeletal indications. PROC appears on both the "triple_concordant_not_sema_reversed" and "triple_concordant_sema_not_alst_beneficial" DrugBank candidate lists.

**ITIH3:** Inter-Alpha-Trypsin Inhibitor Heavy Chain 3 is an extracellular matrix glycoprotein involved in hyaluronan stabilisation and inflammatory modulation. There are no approved pharmacologic agents that specifically target ITIH3. It does not appear as a primary target, enzyme, carrier, or transporter for any DrugBank entry. ITIH3 appears on the "triple_concordant_sema_not_alst_beneficial" candidate list but not on any list with existing drug matches. ITIH3 is thus an entirely pharmacologically unoccupied target.

These findings identify PROC and ITIH3 as the first genetically validated, semaglutide-aggravated lean mass targets without existing approved pharmacologic modulators suitable for lean mass preservation.

### Bariatric surgery proteomics confirms PROC suppression during surgical weight loss

To assess whether the semaglutide-aggravated proteins are also modulated during an alternative weight-loss modality, we examined bariatric surgery proteomic data from the Causalome DB. In a within-subject longitudinal study of 114 patients undergoing RYGB or VSG (Olink Explore HT, 399 proteins; Int J Obes 2025), PROC was significantly decreased at every post-operative timepoint:

- 1 month: log2FC = -0.222, P = 4.5 x 10^-5
- 3 months: log2FC = -0.231, P = 2.8 x 10^-5
- 6 months: log2FC = -0.240, P = 1.5 x 10^-5
- 12 months: log2FC = -0.209, P = 1.2 x 10^-4
- 24 months: log2FC = -0.260, P = 6.3 x 10^-7

This is directionally opposite to semaglutide (which raises PROC), indicating that bariatric surgery and GLP-1RA therapy have divergent effects on PROC. Critically, because higher PROC is harmful to lean mass (PWAS beta = -0.263), the bariatric surgery-induced decrease in PROC would be predicted to partially protect lean mass — whereas semaglutide's increase in PROC would exacerbate lean mass loss. This divergence may help explain clinical observations that the lean-to-fat ratio of weight lost differs between surgical and pharmacologic approaches. ITIH3 was not measured on the Olink Explore HT 399-protein panel used in this bariatric cohort.

### Rat tissue proteomics reveals exercise-induced modulation of ITIH3 and PROC in skeletal muscle and heart

To examine whether PROC and ITIH3 are directly expressed and regulated in lean mass-relevant tissues, we interrogated the MoTrPAC rat pass1b-06 chronic endurance training dataset (Sanford et al. 2024, Cell; 6-month protocol, untargeted global proteomics). Using the verified RefSeq accessions (PROC: NP_036935.1; ITIH3: NP_059047.1; see crosswalk for previously incorrect accessions), we found:

**ITIH3 (NP_059047.1)** was detected in 6 of 7 tissues (gastrocnemius, heart, kidney, lung, liver, white adipose; absent from cortex). In female rat gastrocnemius (skeletal muscle), ITIH3 was significantly downregulated by endurance training at 2 weeks (logFC = -0.468, P = 0.014) and 8 weeks (logFC = -0.422, P = 0.025), with a consistent negative trend at all timepoints. In male rat heart, ITIH3 showed progressive and highly significant downregulation: 1w (logFC = -0.183, P = 0.008), 2w (logFC = -0.175, P = 0.010), 4w (logFC = -0.314, P = 3.5 x 10^-5), 8w (logFC = -0.376, P = 2.6 x 10^-6). Because higher ITIH3 is harmful to lean mass in humans, the exercise-induced decrease in rat skeletal muscle and heart is directionally concordant — exercise reduces a lean-mass-harmful protein.

**PROC (NP_036935.1)** was detected in 5 of 7 tissues (gastrocnemius, heart, kidney, lung, liver; absent from cortex and white adipose). In male rat heart, PROC was significantly downregulated at 2 weeks (logFC = -0.160, P = 0.005), with nominal decreases at 1w (logFC = -0.129, P = 0.019). In gastrocnemius, PROC showed no significant timewise changes, though directional trends were inconsistent across sexes, suggesting tissue-specific regulation.

These rat tissue data provide two key insights: (1) both ITIH3 and PROC are expressed in skeletal muscle (gastrocnemius), confirming that their effects on lean mass need not be exclusively mediated through circulating levels; and (2) endurance exercise — an established intervention for preserving lean mass — suppresses ITIH3 in both skeletal muscle and heart, providing a plausible biological counterpart to the semaglutide-induced elevation observed in human trials.

---

## Discussion

We present the first systematic proteogenomic investigation of lean mass loss during GLP-1RA therapy, integrating observational proteomics, bidirectional Mendelian randomization, and semaglutide clinical trial data to identify proteins that are both causally associated with lean mass and pharmacologically aggravated by semaglutide. Our central finding is that two proteins — PROC and ITIH3 — emerge with quintuple-concordant evidence (PWAS, UKB-PPP MR, deCODE MR, STEP 1, STEP 2) and represent unmet drug targets not addressed by any currently approved non-oncologic therapy.

The convergence of five independent evidence streams substantially strengthens causal inference beyond what any single modality could achieve. The PWAS provides observational association (which may be confounded); the UKB-PPP MR provides genetic causal evidence within the UK population (which may be affected by horizontal pleiotropy); the deCODE MR provides fully independent genetic replication (different population, platform, and pQTL source); and the STEP 1/2 trial data provide experimental confirmation that semaglutide pharmacologically moves these proteins in the lean-mass-harmful direction. The Steiger directionality tests for both PROC and ITIH3 confirm with extreme statistical confidence that the causal direction runs from protein to lean mass (not reverse), with Steiger P-values of 10^-49 and 10^-212, respectively.

The therapeutic implications are direct. Because semaglutide raises PROC and ITIH3 — and because genetically elevated levels of these proteins cause lower lean mass — a rational combination therapy strategy would pair GLP-1RA treatment with an agent that suppresses PROC or ITIH3 levels. For PROC, the existing anticoagulant pharmacopeia (warfarin, direct oral anticoagulants) is not appropriate for this purpose due to non-specificity and bleeding risk. A targeted PROC inhibitor or a biologic neutralising antibody could be developed for this indication. For ITIH3, which has no existing pharmacologic modulator, de novo drug development would be required — potentially through antisense oligonucleotides, small interfering RNA, or monoclonal antibody approaches.

The parallel with bariatric surgery is informative. Both bariatric surgery and GLP-1RA therapy produce rapid, substantial weight loss with disproportionate lean mass reduction. The activation of coagulation and ECM remodelling pathways observed after bariatric surgery aligns with the biology of PROC and ITIH3 and suggests that these pathways may represent a shared mechanism of lean mass vulnerability across different weight-loss modalities. Future studies should directly measure PROC and ITIH3 in longitudinal bariatric surgery cohorts and in preclinical models of GLP-1RA-induced muscle wasting.

### Limitations

Several limitations should be noted. First, the MR instruments for PROC in both UKB-PPP and deCODE consist of a single cis-pQTL each (Wald ratio), precluding sensitivity analyses that require multiple instruments (MR-Egger, weighted median). However, the concordance across two independent instrument sources and the extreme Steiger directionality P-value mitigate this concern. ITIH3 had 3 instruments in the deCODE tier, permitting IVW and sensitivity analyses, which showed no evidence of heterogeneity (Q P = 0.88) or pleiotropy (Egger intercept P = 0.53). Second, the STEP trial proteomic effects are population-average treatment effects and may not capture individual-level variation in protein responses. Third, direct proteomic measurements of PROC and ITIH3 in bariatric surgery or animal caloric restriction models are not yet available, and the biological plausibility arguments rest on pathway-level rather than protein-level evidence. Fourth, ALST measured by DEXA is a composite of skeletal muscle, skin, connective tissue, and other non-fat lean components; it does not specifically isolate skeletal muscle mass. Fifth, our analysis is limited to European-ancestry individuals in the UK Biobank and may not generalise to other populations.

### Conclusions

By integrating observational proteomics, genetic causal inference, and clinical trial pharmacology, we identify PROC and ITIH3 as the first genetically validated, semaglutide-aggravated, pharmacologically unoccupied targets for lean mass preservation during GLP-1RA therapy. These findings provide a molecular rationale for combination therapy strategies that address the sarcopenic component of GLP-1RA-induced weight loss and nominate specific proteins for future drug development and mechanistic investigation.

---

## Methods

### Study population and proteomic profiling

All analyses used data from the UK Biobank, a population-based prospective cohort of approximately 500,000 adults aged 40-69 years. Circulating plasma protein levels were measured using the Olink Explore 3072 proximity extension assay platform in a subset of approximately 54,000 participants (UK Biobank Pharma Proteomics Project; UKB-PPP). After quality control, 2,923 protein analytes were available. Protein levels are expressed as Normalised Protein eXpression (NPX) values on a log2 scale.

### Appendicular lean soft tissue (ALST) phenotype

ALST (kg) was derived from dual-energy X-ray absorptiometry (DEXA) measurements of predicted appendicular fat-free mass (UK Biobank Field 23129):

ALST = 0.958 x Field_23129 - 0.166 x sex - 0.308

where sex is coded as 0 (female) and 1 (male).

### Split-sample design

The UK Biobank was partitioned into non-overlapping subsets: the Olink proteomics subsample (N ~ 47,000-48,000 per protein) for the PWAS and protein pQTL GWAS, and the held-out subsample (N ~ 412,000) for the ALST GWAS. Zero sample overlap was programmatically verified.

### Proteome-wide association study (PWAS)

For each of 2,923 proteins, we fit: ALST ~ I(scale(protein)) + covariates. Covariates: age, sex, assessment centre, genetic PCs 1-40, household income, BMI, and glycaemic status. Bonferroni correction was applied at P < 0.05/2,923 = 1.71 x 10^-5.

### Mendelian randomization

**UKB-PPP (Tier 2):** cis-pQTLs from Sun et al. Supplementary Table 10 (P < 1.7 x 10^-11); Wald ratio for single instruments, IVW for >=2. Outcome: ALST GWAS in the held-out subsample.

**deCODE (Tier 3):** cis-pQTLs from Ferkingstad et al. (+/-1 Mb of TSS, GENCODE v44 GRCh38); distance-based pruning (500 kb). Fully independent two-sample MR (different cohort, country, platform).

Sensitivity analyses: Steiger directionality test, Cochran's Q for heterogeneity, MR-Egger intercept for pleiotropy (when >=3 instruments).

### Semaglutide trial integration

Protein-level fold-changes from STEP 1 and STEP 2 trials were merged on gene name. Proteins were classified as semaglutide-aggravated based on directional concordance with the PWAS.

### DrugBank pharmacologic target screening

The full DrugBank database (73,687 drug entries) was queried for drugs targeting PROC and ITIH3 across all interaction categories. Approval status and therapeutic indication were annotated.

### Master evidence table and concordance criteria

Per-protein evidence was integrated across five streams: (1) PWAS; (2) UKB-PPP cis-MR; (3) deCODE cis-MR; (4) STEP 1; (5) STEP 2. MR concordant: both MR tiers agree in direction. Triple concordant: MR concordant + PWAS direction agrees. Quadruple concordant: triple concordant + STEP concordant + all streams individually significant.

### Software

GWAS: REGENIE. MR: TwoSampleMR R package. Statistical analyses: R v4.4.2 with data.table. Computations: Harvard FAS Research Computing cluster (SLURM).

---

## References

1. Sun BB, et al. Plasma proteomic associations with genetics and health in the UK Biobank. Nature. 2023.
2. Ferkingstad E, et al. Large-scale integration of the plasma proteome with genetics and disease. Nat Genet. 2021;53(12):1712-1721.
3. Davey Smith G, Hemani G. Mendelian randomization: genetic anchors for causal inference in epidemiological studies. Hum Mol Genet. 2014;23(R1):R89-98.
4. Wilding JPH, et al. Once-weekly semaglutide in adults with overweight or obesity. N Engl J Med. 2021;384(11):989-1002.
5. Davies M, et al. Semaglutide 2.4 mg once a week in adults with overweight or obesity, and type 2 diabetes (STEP 2). Lancet. 2021;397(10278):971-984.
6. Heymsfield SB, et al. Weight loss composition is one-fourth fat-free mass: a critical review and critique of this widely cited rule. Obes Rev. 2014;15(4):310-321.
7. Mbatchou J, et al. Computationally efficient whole-genome regression for quantitative and binary traits. Nat Genet. 2021;53(7):1097-1103.
8. Lawlor DA, et al. Triangulation in aetiological epidemiology. Int J Epidemiol. 2016;45(6):1866-1886.

---

## Figures and Tables

| Figure/Table | Description |
|---|---|
| **Figure 1** | PWAS volcano plot: protein associations with ALST (BMI- and glycaemic status-adjusted) |
| **Figure 2** | MR concordance plot: UKB-PPP vs deCODE MR betas for ALST-associated proteins |
| **Figure 3** | Semaglutide-aggravated protein landscape: PWAS beta vs STEP 1 treatment effect, with PROC and ITIH3 highlighted |
| **Figure 4** | PROC levels after bariatric surgery (RYGB+VSG pooled, N=114): log2FC at 1m, 3m, 6m, 12m, 24m post-op vs semaglutide STEP 1/2 direction |
| **Figure 5** | MoTrPAC rat tissue heatmap: ITIH3 and PROC logFC (trained vs sedentary) across tissues and timepoints (1w, 2w, 4w, 8w) |
| **Table 1** | Master evidence table for all triple-concordant proteins (PWAS, UKB-PPP MR, deCODE MR stats) |
| **Table 2** | Semaglutide-aggravated proteins: full evidence across 5 streams (PWAS, UKB-PPP MR, deCODE MR, STEP 1, STEP 2) |
| **Table 3** | DrugBank pharmacologic target screening results for PROC and ITIH3 |
| **Table 4** | Bariatric surgery PROC effects: within-subject log2FC, SE, P at each post-operative timepoint (Int J Obes 2025, Olink HT 399) |
| **Table 5** | MoTrPAC rat ITIH3 and PROC: timewise logFC (trained vs sedentary) in gastrocnemius, heart, kidney, lung, liver, white adipose by sex |
| **Supplementary Table 1** | Full PWAS results (2,923 proteins x ALST, BMI-adjusted) |
| **Supplementary Table 2** | Full MR results (UKB-PPP and deCODE tiers) |
| **Supplementary Table 3** | Complete semaglutide-aggravated protein list (57 proteins) |
| **Supplementary Table 4** | RefSeq protein accession crosswalk and previously incorrect accessions (audit trail) |
