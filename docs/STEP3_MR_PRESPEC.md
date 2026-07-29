# Step 3 (paper): pre-specification — pQTL → ALST (Mendelian randomization)

**GWAS methods (outcome summary stats):** draft text for the same paper is in **`alst_paper/METHODS_GWAS_ALST.md`** (ALST REGENIE, hallmarks hold-out, BMI in covariates). Align MR outcome definition with that document.

**Purpose:** Lock the **MR analysis plan** for Step 3 *before* summarizing or selecting additional proteins, so the paper can defend **primary vs exploratory** and avoid post-hoc winner picking.

**Date (fill when locked):** _______________  
**Locked by (name):** _______________

---

## 1) What the PWAS already provides (data-driven context, not a shopping list)

| Item | Your file / code | Notes |
|------|------------------|--------|
| **Outcome, observational** | `UKB/PEWAS_results/ALST_linear_regression_proteomic_glm_results_adjust_all_glycemic_group_adj_BMI.csv` | `ALST ~ I(scale(protein)) + … + **BMI**` (all-glycemic stratum) |
| **# proteins (validated panel)** | 405 rows with `I(scale(protein_…))` | One β/SE *p* per analyte; **N** ≈ 41k per protein (check `SampleSize` column for exact range) |
| **Triangulation figure** | `regenie_pipeline/scripts/fig_alst_quadrant_stacked.R` | Panel A: ALST volcano; B/C: ALST β vs **BMI/STEP1** & **HbA1c/STEP2** concordance quadrants |
| **Biology highlights (figure)** | `LANDMARK_VOLCANO`, `QUAD_HIGHLIGHT_GENES` in that script | e.g. IGF, IGFBPs, GHR, GDF15, **LEP**, CRP, FGF21, ACAN, muscle/bone (MSTN, SOST, FST) |
| **Existing MR (BMI / HbA1c, not ALST)** | `regenie_pipeline/results/twosampleMR/…` | **No ALST outcome yet** — Step 3 is **new** |

**Important:** The **estimand** in PWAS is association of protein with **ALST conditional on measured BMI** (and other pre-specified covariates). The MR estimand (below) should be phrased separately (genetic; optionally **MVMR** to align with a “BMI-genetics independent” *causal* story).

---

## 2) Pre-registered primary MR analyses (edit **before** unblinding any ALST-GWAS summary for analyst choice)

**2.1 Exposures (circulating protein), closed list for *primary* MR**

*Rule:* The **primary** set must be a **short, theory-driven list** fixed from **biology + your pre-existing highlight list** — **not** “top *p* from PWAS” after you see the ALST-GWAS.

**Proposed default primary set (8 genes, matches `QUAD_HIGHLIGHT_GENES` in the figure code):**

| Gene | Rationale (one line) |
|------|----------------------|
| **LEP** | Adipokine; strong inverse **obs** ALST\|BMI; candidate for MV/BMI context |
| **IGF1** | Core growth / lean anabolism |
| **IGFBP2** | IGF axis; metabolic regulation |
| **IGFBP3** | IGF transport / axis |
| **GHR** | Growth hormone sensitivity |
| **GDF15** | Metabolic stress / cachexia-related biology |
| **ACAN** | Cartilage / ECM; lean-structural |
| **CRP** | Inflammation (confounder/pleiotropy check) |
| **FGF21** | Metabolic hormone; overlap with triangulation context |

*If you want exactly 8 as in the script, drop one of the last two (e.g. FGF21 to supplement only). **Lock the list** in the table below.*

| Locked primary genes (write-in): | |
|----------------------------------|---|
| 1. |  |
| 2. |  |
| … |  |

**2.2 Secondary / exploratory (allowed but clearly labeled in supplement)**

- All **FDR < 0.05** in ALST PWAS (405 tests), in **Supplement only**, with **FDR** not re-interpreted as primary MR.
- **Optional** **top *k* by *p* not in primary** — only if you add a line in pre-spec: “no more than *k* = … **prespecified** before seeing MR results.”

**2.3 Outcome for MR**

| Choice | Pre-spec (check one) |
|--------|----------------------|
| **A (preferred for consistency with the paper’s GWAS line)** | **ALST (appendicular lean soft tissue)**, from **BMI-adj. REGENIE** hallmarks hold-out, **males + females** in sample who defined the GWAS — **public or team summary** format with **same** `covar` scheme as in `generate_inputs.R` (BMI in model). |
| **B (sensitivity only)** | FFM- or height-related endophenotype **only** if you pre-specify a **single** secondary outcome before MR. |

**Outcome file (path + build + *N*):** *fill after ALST GWA is complete*  
`_________________________________________________________________`

**2.4 Instruments (exposure = protein)**

*Pre-specify; do not switch after looking at F-stats.*

- **Source A (default):** **deCODE** cis-pQTL summary statistics for each gene/protein (same build as your prior BMI/HbA1c MR if possible).
- **Cis window:** e.g. **±1 Mb** of TSS (state exact window used for BMI/HbA1c work).
- **Clumping / LD:** e.g. **1000G EUR**, **r² = 0.001**, **kb = 10,000** (match prior papers or document change).
- **Min instruments:** e.g. **≥3** uncorrelated SNPs for IVW **or** report Wald ratio for **1** SNP with F-stat on the IV.
- **F-stat:** report; flag **<10** as weak; primary discussion focuses on **F ≥ 10** unless only sensitivity.

**2.5 MR estimators (primary and sensitivity)**

| Analysis | When |
|----------|------|
| **IVW (multi-SNP)** | Default primary |
| **Weighted median, Egger (intercept)** | Sensitivity; pleiotropy |
| **MVMR: protein + BMI** (genetic score for both) | **If** the main claim is “**BMI-independence**” at the **genetic** level — pre-spec that **BMI** instrument set (e.g. 74 loci, Yengo et al.) and note correlation between instruments. |
| **Steiger** | If **direction of effect** (protein vs ALST) could be confused |

**2.6 Colocalization (optional, pre-spec 1: yes / 0: no)**

- [ ] For **LEP** locus (and at most **2** other **primary** genes), **coloc** between **(i)** pQTL, **(ii)** **ALST** GWAS, **(iii)** optionally **BMI** GWAS — pre-spec *H0/H4* thresholds and **DON’T** add loci after seeing overlap.

---

## 3) What is **not** done yet (checklist to complete Step 3)

- [ ] **ALST GWA (BMI-adj.)** run **finished** and exported to **summary-stat** format (CHR, POS, EA, NEA, BETA, SE, *P*, *N*).
- [ ] **Instrument** files per primary gene (deCODE) aligned to **outcome** build.
- [ ] R / TwoSampleMR (or in-house) pipeline run with **one command script** and **one output** table per pre-spec; **date-stamped** log.
- [ ] **MVMR** (if pre-spec) with **documented** BMI instrument list.
- [ ] **Supplemental** table: all primary + secondary with full sensitivity columns.
- [ ] **Manuscript** Methods: single paragraph **estimand** (PWAS vs MR vs MVMR).

---

## 4) Files to reference in the supplement (paths)

- PWAS: `ALST_linear_regression_proteomic_glm_results_adjust_all_glycemic_group_adj_BMI.csv`
- Figure: `Fig_ALST_Quadrant_Stacked.pdf` (from `fig_alst_quadrant_stacked.R`)
- MR outputs (to be added): e.g. `alst_paper/mr_protein_to_alst/` (create on run)

---

## 5) One-paragraph “Methods” text you can paste (after filling brackets)

*We pre-specified a set of *N* (*list genes*) to test for a causal effect of *genetically predicted* circulating protein *P* on appendicular lean soft tissue (ALST) using two-sample Mendelian randomization. We used *cis* pQTLs from *deCODE* as instruments, clumped in *1000G EUR* *[*parameters*]*. The outcome was summary statistics for ALST from a UK Biobank genome-wide association analysis adjusted for BMI and other covariates *[*ref inputs*]*. The primary estimate was inverse-variance weighted (IVW); we assessed pleiotropy via MR-Egger intercept and, pre-specified, multivariable MR including genetic predictors of BMI. Observational protein–ALST associations were estimated separately with multivariable adjustment including BMI, and are reported as a distinct estimand from MR.*

---

*End. Revise the gene table once; do not add “primary” genes after MR effect sizes are known.*
