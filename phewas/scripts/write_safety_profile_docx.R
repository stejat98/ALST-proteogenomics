#!/usr/bin/env Rscript
# Generate Word document: PheWAS-MR safety profile results section



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(officer)
  library(data.table)
})

OUT <- file.path(RESULTS_DIR, "phewas")

doc <- read_docx()

# --- Title ---
doc <- body_add_par(doc, "Phenome-wide safety profiling of ITIH3 and HYAL1 as drug targets for lean mass preservation",
                    style = "heading 1")

# --- Results section ---
doc <- body_add_par(doc, "Results", style = "heading 2")
doc <- body_add_par(doc, "PheWAS-MR safety profile of ITIH3 and HYAL1", style = "heading 3")

doc <- body_add_par(doc, paste0(
  "To characterize potential adverse on-target effects of therapeutically modulating ITIH3 and HYAL1, ",
  "we performed a phenome-wide association study (PheWAS) followed by cis-Mendelian randomization (MR) ",
  "for each protein\u2019s cis-pQTL instruments across 1,003 and 652 unique GWAS outcomes, respectively, ",
  "accessed through the IEU OpenGWAS platform. GWAS outcomes spanned seven major databases including ",
  "the EBI GWAS Catalog, UK Biobank, FinnGen, BioBank Japan, and consortium meta-analyses. ",
  "To ensure valid two-sample MR inference, we analyzed two independent exposure tiers: ",
  "(i) a UKB-PPP tier (Olink, European, N \u2248 54,000; Sun et al., Nature 2023), restricted to ",
  "non-UK Biobank outcome GWAS to avoid sample overlap; and ",
  "(ii) a deCODE tier (SomaScan, Icelandic, N \u2248 35,000; Ferkingstad et al., Nat Genet 2021), ",
  "which is fully independent of all outcome cohorts. ",
  "Alleles were explicitly harmonized between exposure and outcome datasets prior to MR estimation. ",
  "For the deCODE tier, where three independent cis-pQTL instruments were available for both proteins, ",
  "we computed inverse-variance weighted (IVW) estimates as the primary analysis, ",
  "with Cochran\u2019s Q test for heterogeneity and the MR-Egger intercept test for directional pleiotropy. ",
  "For the UKB-PPP tier (single instrument per protein), Wald ratio estimates with delta-method ",
  "standard errors were used. All MR effect sizes are reported per 1-SD genetically proxied increase ",
  "in circulating protein level."))

doc <- body_add_par(doc, "")

# --- ITIH3 ---
doc <- body_add_par(doc, "ITIH3", style = "heading 3")

doc <- body_add_par(doc, paste0(
  "For ITIH3, we queried four cis-pQTL instruments (rs9881468 from UKB-PPP; rs34017441, rs6802320, ",
  "and rs191276410 from deCODE) against 1,762 variant\u2013trait associations across 1,003 unique GWAS, ",
  "including 123 FinnGen R12 endpoints. ",
  "In the deCODE tier (813 outcomes tested after deduplication; Bonferroni threshold P < 6.2 \u00d7 10\u207b\u2075), ",
  "270 associations reached Bonferroni significance."))

doc <- body_add_par(doc, "")

doc <- body_add_par(doc, paste0(
  "The most prominent safety-relevant signal was a consistent association with osteoarthritis. ",
  "Genetically proxied higher ITIH3 was associated with increased risk of hip osteoarthritis ",
  "(IVW \u03b2 = 0.163, 95% CI 0.121\u20130.204, P = 1.4 \u00d7 10\u207b\u00b9\u2074; 2-SNP IVW, Cochran\u2019s Q P = 0.997) ",
  "and combined hip or knee osteoarthritis (\u03b2 = 0.105, 95% CI 0.078\u20130.132, P = 3.1 \u00d7 10\u207b\u00b9\u2074). ",
  "This signal was independently replicated across multiple FinnGen coxarthrosis endpoints ",
  "(primary bilateral coxarthrosis, coxarthrosis with hip surgery, coxarthrosis primary). ",
  "Because the therapeutic strategy is to lower ITIH3, this association predicts a beneficial ",
  "reduction in osteoarthritis risk\u2014a clinically relevant co-benefit for patients receiving ",
  "GLP-1RA therapy, who are frequently obese with high baseline OA burden."))

doc <- body_add_par(doc, "")

doc <- body_add_par(doc, paste0(
  "Genetically proxied higher ITIH3 was also associated with increased hypertension risk ",
  "(\u03b2 = 0.011, 95% CI 0.008\u20130.015, P = 1.3 \u00d7 10\u207b\u00b9\u00b2; 2-SNP IVW, Q P = 0.577), ",
  "suggesting that ITIH3 lowering would confer a modest blood pressure benefit."))

doc <- body_add_par(doc, "")

doc <- body_add_par(doc, paste0(
  "Potential adverse signals included associations with renal biomarkers: genetically proxied ",
  "higher ITIH3 was associated with lower serum creatinine (\u03b2 = \u22120.032, 95% CI \u22120.039 to \u22120.026, ",
  "P = 9.6 \u00d7 10\u207b\u00b2\u2075; Q P = 0.229) and higher estimated glomerular filtration rate ",
  "(\u03b2 = 0.004, P = 2.2 \u00d7 10\u207b\u00b9\u2079; Q P = 0.915), implying that ITIH3 lowering could mildly ",
  "increase creatinine and decrease eGFR. The effect sizes are small (\u03b2 < 0.05 SD per 1-SD protein change) ",
  "and would require monitoring in a clinical development program. Similarly, ITIH3 lowering was ",
  "associated with a modest increase in gamma-glutamyl transpeptidase ",
  "(\u03b2 = \u22120.026, P = 3.0 \u00d7 10\u207b\u00b9\u2074 for the forward direction; Q P = 0.965)."))

doc <- body_add_par(doc, "")

doc <- body_add_par(doc, paste0(
  "Associations with neuropsychiatric traits were observed, including schizophrenia ",
  "(\u03b2 = \u22120.132, 95% CI \u22120.169 to \u22120.095, P = 3.8 \u00d7 10\u207b\u00b9\u00b2; 2-SNP IVW, Q P = 0.240). ",
  "However, ITIH3 maps to chromosome 3p21.1, a region harboring established schizophrenia GWAS loci, ",
  "raising the possibility that this signal reflects linkage disequilibrium with nearby psychiatric risk ",
  "variants rather than a causal on-target effect of ITIH3 protein levels. ",
  "Formal colocalization analysis would be required to distinguish shared causal variants from LD confounding ",
  "at this locus."))

doc <- body_add_par(doc, "")

# --- HYAL1 ---
doc <- body_add_par(doc, "HYAL1", style = "heading 3")

doc <- body_add_par(doc, paste0(
  "For HYAL1, we queried three cis-pQTL instruments (rs116482870 from UKB-PPP; rs116482870, rs115594777, ",
  "and rs141260127 from deCODE) against 963 variant\u2013trait associations across 652 unique GWAS, ",
  "including 98 FinnGen endpoints. ",
  "In the deCODE tier (648 outcomes tested; Bonferroni threshold P < 7.7 \u00d7 10\u207b\u2075), ",
  "174 associations reached Bonferroni significance. ",
  "The 3-instrument IVW analyses showed no evidence of directional pleiotropy ",
  "(MR-Egger intercept P = 0.39 for the top-ranked association)."))

doc <- body_add_par(doc, "")

doc <- body_add_par(doc, paste0(
  "Confirmatory body composition associations were observed: genetically proxied higher HYAL1 was ",
  "associated with lower appendicular lean mass (\u03b2 = \u22120.085, 95% CI \u22120.109 to \u22120.060, ",
  "P = 2.1 \u00d7 10\u207b\u00b9\u00b9; 3-SNP IVW, Q P = 0.128, Egger intercept P = 0.084) ",
  "and lower hand grip strength (\u03b2 = \u22120.044, 95% CI \u22120.063 to \u22120.025, ",
  "P = 6.9 \u00d7 10\u207b\u2076; 3-SNP IVW, Q P = 0.250), ",
  "consistent with the primary PWAS findings and confirming HYAL1 as a causal lean mass determinant. ",
  "Lean mass outcome GWAS were from Pei et al. (Nat Commun 2020; N = 450,243; DEXA-derived appendicular lean mass) ",
  "and Mbatchou et al. (Nat Genet 2021; N = 406,552; UKB hand grip strength), ",
  "both in European-ancestry populations and fully independent of the deCODE exposure cohort."))

doc <- body_add_par(doc, "")

doc <- body_add_par(doc, paste0(
  "The most prominent adverse signal for HYAL1 was a strong association with inflammatory bowel disease (IBD). ",
  "Genetically proxied higher HYAL1 was associated with reduced IBD risk ",
  "(\u03b2 = \u22120.561, 95% CI \u22120.727 to \u22120.395, P = 3.9 \u00d7 10\u207b\u00b9\u00b9; 3-SNP IVW, Q P = 0.160, ",
  "Egger intercept P = 0.651), with concordant effects on Crohn\u2019s disease ",
  "(\u03b2 = \u22120.777, P = 3.2 \u00d7 10\u207b\u2076; 2-SNP IVW) and ulcerative colitis ",
  "(\u03b2 = \u22120.589, P = 3.0 \u00d7 10\u207b\u2077; 2-SNP IVW). ",
  "This implies that therapeutic lowering of HYAL1 would increase IBD risk by approximately 0.56 SD per 1-SD ",
  "protein reduction. The effect is biologically coherent: HYAL1 (hyaluronidase-1) degrades hyaluronic acid (HA), ",
  "a major glycosaminoglycan component of the intestinal mucosal barrier. Reduced HYAL1 activity would be expected ",
  "to alter HA turnover in the gut, potentially disrupting barrier integrity and promoting inflammatory pathology. ",
  "The absence of evidence for directional pleiotropy (Egger intercept P = 0.651) and the consistency across ",
  "IBD subtypes strengthen the inference that this represents a genuine on-target adverse effect."))

doc <- body_add_par(doc, "")

doc <- body_add_par(doc, paste0(
  "A second notable adverse signal was the association with bone mineral density. ",
  "Genetically proxied higher HYAL1 was associated with increased heel BMD ",
  "(\u03b2 = 0.068, 95% CI 0.042\u20130.094, P = 3.5 \u00d7 10\u207b\u2077; 2-SNP IVW, Q P = 0.653), ",
  "indicating that HYAL1 lowering could reduce bone density. This is mechanistically plausible: ",
  "HYAL1-mediated HA degradation participates in extracellular matrix remodeling in bone tissue. ",
  "In the context of GLP-1RA therapy, where patients already experience bone density reduction during ",
  "weight loss, this compounding effect raises additional safety concerns."))

doc <- body_add_par(doc, "")

doc <- body_add_par(doc, paste0(
  "Partially offsetting these concerns, HYAL1 lowering would be predicted to reduce BMI ",
  "(\u03b2 = 0.107, P = 8.8 \u00d7 10\u207b\u00b9\u00b2; 3-SNP IVW, Q P = 0.103, Egger intercept P = 0.725), ",
  "which is directionally synergistic with GLP-1RA therapy, and to improve renal function ",
  "(creatinine \u03b2 = 0.074, P = 2.3 \u00d7 10\u207b\u00b9\u2070; eGFR \u03b2 = \u22120.010, P = 1.0 \u00d7 10\u207b\u2079). ",
  "Associations with reduced coronary artery disease risk (\u03b2 = 0.184, P = 1.5 \u00d7 10\u207b\u2075) ",
  "and reduced sleeplessness/insomnia (\u03b2 = 0.049, P = 4.1 \u00d7 10\u207b\u2077; 3-SNP IVW) were also observed."))

doc <- body_add_par(doc, "")

# --- Comparative assessment ---
doc <- body_add_par(doc, "Comparative safety assessment", style = "heading 3")

doc <- body_add_par(doc, paste0(
  "Taken together, these results indicate that ITIH3 has a more favourable safety profile as a ",
  "systemic drug target for lean mass preservation. Therapeutic lowering of ITIH3 is predicted to ",
  "confer co-benefits in osteoarthritis (IVW \u03b2 = 0.163 for hip OA per 1-SD increase in protein) ",
  "and hypertension (IVW \u03b2 = 0.011), with only modest adverse signals in renal biomarkers and ",
  "liver enzymes. The neuropsychiatric signal at the 3p21 locus requires colocalization to adjudicate ",
  "but is likely attributable to linkage disequilibrium with nearby schizophrenia risk variants rather than ",
  "on-target ITIH3 pharmacology."))

doc <- body_add_par(doc, "")

doc <- body_add_par(doc, paste0(
  "HYAL1, despite exhibiting a stronger genetically proxied effect on lean mass ",
  "(IVW \u03b2 = \u22120.085, P = 2.1 \u00d7 10\u207b\u00b9\u00b9 vs. ITIH3 not reaching Bonferroni in the deCODE PheWAS), ",
  "presents substantive safety concerns that could limit systemic drug development. ",
  "The IBD signal is large (\u03b2 = \u22120.561), replicated across Crohn\u2019s disease and ulcerative colitis, ",
  "biologically coherent with hyaluronidase function in gut barrier maintenance, and robust to ",
  "pleiotropy assessment (Egger intercept P = 0.651). The bone density signal compounds risk in a ",
  "patient population already susceptible to bone loss during GLP-1RA-induced weight reduction. ",
  "These findings suggest that if HYAL1 is pursued as a therapeutic target, tissue-targeted delivery ",
  "strategies (e.g., skeletal muscle-specific antisense oligonucleotides or antibody-drug conjugates) ",
  "may be necessary to avoid systemic gastrointestinal and skeletal adverse effects."))

doc <- body_add_par(doc, "")

# --- Methods paragraph ---
doc <- body_add_par(doc, "Methods: PheWAS-MR safety profiling", style = "heading 3")

doc <- body_add_par(doc, paste0(
  "Cis-pQTL instruments for ITIH3 and HYAL1 were obtained from two independent proteomic GWAS: ",
  "UKB-PPP (Sun et al., Nature 2023; Olink Explore 3072; N = 54,219; European ancestry) and ",
  "deCODE (Ferkingstad et al., Nat Genet 2021; SomaScan; N \u2248 35,559; Icelandic). ",
  "For ITIH3, one UKB-PPP instrument (rs9881468; F = 2,452) and three deCODE instruments ",
  "(rs34017441, F = 6,913; rs6802320, F = 3,072; rs191276410, F = 1,132) were used. ",
  "For HYAL1, one UKB-PPP instrument (rs116482870; F = 1,825) and three deCODE instruments ",
  "(rs116482870, F = 200; rs115594777, F = 67; rs141260127, F = 60) were used."))

doc <- body_add_par(doc, "")

doc <- body_add_par(doc, paste0(
  "Phenome-wide variant\u2013trait associations were queried from the IEU OpenGWAS database using the ",
  "ieugwasr R package (v1.1.0), with a P-value threshold of 0.01 across seven batches: ",
  "EBI GWAS Catalog (ebi-a), IEU curated (ieu-a, ieu-b), UK Biobank (ukb-b, ukb-d), ",
  "FinnGen (finn-b), and BioBank Japan (bbj-a). ",
  "To maintain two-sample MR validity, UKB-PPP exposure instruments were restricted to non-UK Biobank ",
  "outcome GWAS (excluding ukb-b and ukb-d batches), while deCODE instruments were used against all outcomes. ",
  "Effect alleles were explicitly harmonized between exposure and outcome datasets, with strand-flip ",
  "resolution for complementary alleles."))

doc <- body_add_par(doc, "")

doc <- body_add_par(doc, paste0(
  "For single-instrument analyses (UKB-PPP tier), the Wald ratio estimator was used with delta-method ",
  "standard errors. For multi-instrument analyses (deCODE tier; 3 SNPs for each protein), ",
  "the primary estimate was the fixed-effects inverse-variance weighted (IVW) MR estimate, ",
  "with Cochran\u2019s Q statistic for heterogeneity and the MR-Egger intercept test for directional pleiotropy ",
  "as sensitivity analyses. The weighted median estimator was additionally computed as a robust alternative. ",
  "All MR effect sizes are reported per 1-SD genetically proxied increase in circulating protein level. ",
  "Bonferroni correction was applied within each protein\u2013tier combination, and Benjamini\u2013Hochberg ",
  "FDR at 5% was reported as a secondary threshold. ",
  "Trait associations were categorized into 14 clinically meaningful groups using keyword matching on trait names."))

# Save
outpath <- file.path(OUT, "PheWAS_MR_safety_profile_results_section.docx")
print(doc, target = outpath)
cat("Written:", outpath, "\n")
