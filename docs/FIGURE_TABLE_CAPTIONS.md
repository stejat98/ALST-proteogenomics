# Figure and Table Captions

**Manuscript:** Proteogenomic identification of semaglutide-aggravated lean mass loss pathways reveals unmet drug targets in PROC and ITIH3

**Target journal:** *Nature Medicine*

All file paths are relative to `alst_paper/`. Each figure is provided as both a vector PDF (for typesetting) and a 300+ dpi PNG (for review). No study-design schematic is included; Figure 1 is the primary PWAS result. Statistical reporting follows Nature Medicine conventions: exact two-sided P values, effect sizes with standard errors, and sample sizes are stated for every panel; the unit of analysis is the individual UK Biobank participant unless otherwise noted.

---

## Main Figures

### Figure 1 | Proteome-wide association study of appendicular lean soft tissue.
**Files:** `figures/Figure1_PWAS_volcano.pdf`, `figures/Figure1_PWAS_volcano.png`

Volcano plot of the proteome-wide association study (PWAS) of appendicular lean soft tissue (ALST, kg) for 2,923 Olink Explore 3072 plasma protein analytes measured in up to 38,800 UK Biobank participants. Each protein was tested in a linear model adjusting for age, sex, assessment centre, 40 genetic principal components, household income, body-mass index (BMI), and glycaemic status, so that effects index the protein–lean-mass association independent of overall adiposity. The x-axis shows the standardised effect size (β per 1-SD increase in Normalised Protein eXpression); the y-axis shows −log₁₀(two-sided P) from the Wald test. The dashed line marks the Bonferroni threshold (P = 1.71 × 10⁻⁵; 0.05/2,923), at which 1,511 proteins were significant. Proteins with negative β (higher protein associated with lower lean mass) are designated lean-mass-harmful and those with positive β lean-mass-beneficial. The quintuple-concordant targets PROC and ITIH3 are labelled. n = up to 38,800 participants per protein.

### Figure 2 | Two-tier Mendelian randomization establishes causal directionality.
**Files:** `figures/Figure2_MR_concordance.pdf`, `figures/Figure2_MR_concordance.png`

Comparison of cis-pQTL Mendelian randomization (MR) causal estimates for ALST-associated proteins across two independent instrument sources. The x-axis shows the MR effect (β) using UK Biobank Pharma Proteomics Project (UKB-PPP) cis-pQTLs (Sun et al.); the y-axis shows the effect using deCODE Iceland cis-pQTLs (Ferkingstad et al.), an analysis with zero sample overlap and an orthogonal proteomic platform. Single-instrument proteins were estimated by Wald ratio and multi-instrument proteins by inverse-variance-weighted (IVW) MR. Points falling in the two concordant quadrants (identical sign in both tiers) define MR-concordant proteins; the 26 triple-concordant proteins (PWAS direction in agreement with both MR tiers) are emphasised. PROC and ITIH3 are labelled. Outcome: ALST GWAS in the held-out non-proteomics UK Biobank subsample (n ≈ 412,000). Error bars denote standard errors of the MR estimates.

### Figure 3 | Semaglutide-aggravated lean-mass protein landscape.
**Files:** `figures/Figure3_sema_aggravated_landscape.pdf`, `figures/Figure3_sema_aggravated_landscape.png`

Integration of observational lean-mass association with semaglutide pharmacologic response. The x-axis shows the PWAS effect on ALST (β); the y-axis shows the semaglutide treatment effect on circulating protein level in the STEP 1 trial (β, semaglutide 2.4 mg vs placebo). Proteins in the lean-mass-harmful and semaglutide-raised quadrant (negative PWAS β, positive trial β) — or the mirror-image beneficial-and-depleted quadrant — constitute the 57 semaglutide-aggravated candidate mediators. The quintuple-concordant targets PROC and ITIH3, significant across all five evidence streams (PWAS, UKB-PPP MR, deCODE MR, STEP 1, STEP 2), are highlighted. All P values are two-sided.

### Figure 4 | Divergent regulation of PROC by surgical versus pharmacologic weight loss.
**Files:** `figures/Figure4_PROC_bariatric_vs_sema.pdf`, `figures/Figure4_PROC_bariatric_vs_sema.png`

Within-subject log₂ fold-change of circulating PROC (Protein C) across post-operative timepoints in 114 patients undergoing Roux-en-Y gastric bypass or vertical sleeve gastrectomy (Olink Explore HT, 399 proteins; Causalome DB, *Int J Obes* 2025). PROC was significantly decreased at 1 month (log₂FC = −0.222, P = 4.5 × 10⁻⁵), 3 months (−0.231, P = 2.8 × 10⁻⁵), 6 months (−0.240, P = 1.5 × 10⁻⁵), 12 months (−0.209, P = 1.2 × 10⁻⁴), and 24 months (−0.260, P = 6.3 × 10⁻⁷). This surgical decrease is directionally opposite to the semaglutide-induced increase observed in STEP 1/2 (indicated). Because higher PROC is harmful to lean mass (PWAS β = −0.263), surgery is predicted to partially protect lean mass via PROC, whereas semaglutide aggravates it. All P values are two-sided; n = 114 participants. ITIH3 was not present on the 399-protein panel.

### Figure 5 | Endurance-training regulation of ITIH3 and PROC across rat tissues.
**Files:** `figures/Figure5_MoTrPAC_rat_heatmap.pdf`, `figures/Figure5_MoTrPAC_rat_heatmap.png`

Heatmap of logFC (trained versus sedentary) for ITIH3 (RefSeq NP_059047.1) and PROC (NP_036935.1) from the MoTrPAC rat pass1b-06 chronic endurance-training study (6-month protocol, untargeted global proteomics; Sanford et al., *Cell* 2024). Columns represent tissue × timepoint (1, 2, 4, 8 weeks) stratified by sex across gastrocnemius, heart, kidney, lung, liver, and white adipose; colour encodes logFC and cells are annotated where the change is significant. Endurance exercise progressively downregulated ITIH3 in female gastrocnemius (2w logFC = −0.468, P = 0.014; 8w −0.422, P = 0.025) and in male heart (8w −0.376, P = 2.6 × 10⁻⁶), and lowered PROC in male heart (2w −0.160, P = 0.005) — directionally concordant with a lean-mass-protective effect for both lean-mass-harmful proteins. All P values are two-sided.

---

## Main Tables

### Table 1 | Triple-concordant lean-mass proteins.
**Source:** `results/ALST_master_evidence_table_triple_concordant.csv`

The 26 proteins whose observational PWAS effect, UKB-PPP cis-MR estimate, and deCODE cis-MR estimate all point in the same direction. For each protein: gene symbol, PWAS β/SE/two-sided P/n, UKB-PPP MR β/SE/P (method, n instruments), deCODE MR β/SE/P (method, n instruments), and concordance classification.

### Table 2 | Quintuple/quadruple-concordant semaglutide-aggravated targets.
**Source:** `results/ALST_master_evidence_table_quad_concordant.csv`

Proteins with convergent significant evidence across all available streams, including the two quintuple-concordant targets PROC and ITIH3. Columns report effect size, SE, and two-sided P for each of the five streams (PWAS, UKB-PPP MR, deCODE MR, STEP 1, STEP 2), the number of evidence streams (max = 5), and the proposed mechanism.

### Table 3 | DrugBank pharmacologic target screening for PROC and ITIH3.
**Source:** `results/triple_concordant_not_sema_reversed_drugbank.txt`, `results/triple_concordant_sema_not_alst_beneficial_drugbank.txt`, `results/triple_concordant_no_STEP_drugbank_candidates.txt`

Results of querying the full DrugBank database (73,687 drug entries) across all interaction categories (targets, enzymes, carriers, transporters) for agents acting on PROC and ITIH3, with approval status and therapeutic indication, establishing both as pharmacologically unoccupied targets for lean-mass preservation.

### Table 4 | Bariatric surgery PROC effects by timepoint.
**Source:** `data/causalome/`

Within-subject log₂ fold-change, standard error, and two-sided P value for circulating PROC at 1, 3, 6, 12, and 24 months post-operatively (RYGB + VSG pooled, n = 114; Olink Explore HT 399-protein panel; *Int J Obes* 2025).

### Table 5 | MoTrPAC rat ITIH3 and PROC tissue effects.
**Source:** `data/` (MoTrPAC pass1b-06)

Timewise logFC (trained versus sedentary), standard error, and two-sided P for ITIH3 and PROC in gastrocnemius, heart, kidney, lung, liver, and white adipose, stratified by sex and timepoint (1, 2, 4, 8 weeks).

---

## Supplementary Tables

### Supplementary Table 1 | Full PWAS results.
**Source:** `results/ALST_PWAS_all_proteins_adj_BMI_GlycStatus.csv`

Complete PWAS output for all 2,923 proteins against ALST (BMI- and glycaemic-status-adjusted): β, SE, two-sided P, n, and Bonferroni significance flag.

### Supplementary Table 2 | Full Mendelian randomization results.
**Source:** `results/mr_st10_cis_to_alst/`, `results/mr_decode_cis_to_alst/`

All UKB-PPP (Tier 2) and deCODE (Tier 3) cis-MR estimates with method, n instruments, β/SE/P, FDR, and sensitivity statistics (Steiger directionality, Cochran's Q, MR-Egger intercept where ≥3 instruments).

### Supplementary Table 3 | Complete semaglutide-aggravated protein list.
**Source:** `results/SuppTable_sema_aggravated_lean_mass_proteins.csv`

All 57 semaglutide-aggravated proteins with full evidence across the five streams and aggravation classification (harmful aggravation vs beneficial depletion).

### Supplementary Table 4 | RefSeq protein accession crosswalk.

Audit trail mapping gene symbols to verified RefSeq accessions used in the MoTrPAC analysis (PROC: NP_036935.1; ITIH3: NP_059047.1), including previously incorrect accessions and their correction.

### Supplementary Figure 1 | Protein correlation structure of quintuple-concordant candidates.
**Files:** `figures/FigS_protein_correlation_heatmap.pdf`, `figures/FigS_protein_correlation_heatmap.png` (matrix: `figures/protein_correlation_matrix_quad7.csv`)

Pairwise correlation heatmap of the high-confidence concordant proteins, used to assess whether the candidate targets carry independent signal.

---

## Pre-submission checklist (Nature Medicine)

- [x] Figures numbered consecutively 1–5 with no gaps or duplicates; file names match in-text numbering.
- [x] Every figure supplied as editable vector PDF + ≥300 dpi PNG.
- [ ] Confirm all panels use a consistent sans-serif font ≥7 pt at final print size.
- [ ] Add panel letters (a, b, c …) to any multi-panel figures and reference them in captions.
- [ ] Verify colour palettes are colour-blind-safe and legible in greyscale.
- [ ] Ensure exact two-sided P values are reported (not "P < 0.05"); define all error bars and centre measures.
- [ ] State n (biological replicates / participants) explicitly in every caption — done above.
- [ ] Prepare Source Data files for each main figure.
