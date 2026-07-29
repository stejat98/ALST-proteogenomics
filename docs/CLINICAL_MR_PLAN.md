# Clinical Endpoint MR Plan: Protein → Sarcopenia-related outcomes

**Status:** Alignment document — decisions needed before implementation  
**Created:** 2026-04-29  
**Context:** Extends the protein → ALST MR (tiers 1–3) to clinically meaningful downstream endpoints using ST10 cis-pQTL instruments. Goal is Nature Medicine / Lancet Diabetes & Endocrinology submission.

---

## 1) Rationale

The protein → ALST MR establishes that genetically proxied protein levels causally affect lean mass. To strengthen the translational narrative, we test whether the same proteins also causally affect the **clinical consequences of low lean mass**: weakness, fractures, mortality, and metabolic disease. This "protein → intermediate (ALST) → hard endpoint" chain is a key expectation of top-tier reviewers.

---

## 2) Instruments (shared across all outcomes)

**Primary:** UKB-PPP ST10 cis-pQTLs (Sun et al. *Nature* 2023), restricted to the ~1,149 proteins with MR results in the protein → ALST analysis. These are unadjusted (marginal) cis instruments.

**Secondary / sensitivity:** deCODE cis-pQTLs (Ferkingstad et al. *Nat Genet* 2021) for the subset with available files — true external instruments.

**Protein subset for clinical MR:** Candidate approaches (to discuss):
- (a) All ALST Bonferroni-significant proteins with ST10 instruments (~1,149)
- (b) Only proteins with significant MR for ALST (FDR < 0.05 in tier 2, ~180 proteins)
- (c) Only proteins concordant across PWAS + MR + STEP (triangulated hits)

Option (b) or (c) reduces the multiple testing burden and sharpens the causal chain story.

---

## 3) Outcome prioritization

### Tier A — Core sarcopenia endpoints (high priority)

| # | Outcome | Type | Proposed GWAS source | Sample overlap with ST10 | BMI-adjust? | Notes |
|---|---------|------|---------------------|--------------------------|-------------|-------|
| 1 | **Grip strength** (max, continuous kg) | Continuous | UKB held-out REGENIE GWAS | Partial (different UKB subsample) | **Decision needed** | EWGSOP2 diagnostic criterion for sarcopenia; high power (continuous); canonical measure |
| 2 | **Walking pace** (slow/average/fast) | Ordinal/binary | UKB held-out REGENIE GWAS | Partial | **Decision needed** | EWGSOP2 physical performance criterion; UKB field 924 |
| 3 | **Hip fracture** (incident) | Binary | FinnGen (`finn-b-HIP_FRACTURE` or `finn-b-S14_HIPFX`) | **Zero** (Finland vs UK) | No (FinnGen standard) | Hard clinical endpoint; directly actionable; large N in FinnGen |
| 4 | **All-cause mortality** | Binary / time-to-event | External consortium (Timmers et al. *eLife* 2019; or Deelen et al.) | **Zero** | No (external) | Ultimate hard endpoint; parental lifespan GWAS available on OpenGWAS |

### Tier B — Metabolic / geriatric outcomes (supports the semaglutide narrative)

| # | Outcome | Type | Proposed GWAS source | Sample overlap with ST10 | BMI-adjust? | Notes |
|---|---------|------|---------------------|--------------------------|-------------|-------|
| 5 | **Incident T2D** | Binary | DIAGRAM consortium (Mahajan et al. *Nat Genet* 2022) or FinnGen T2D | **Zero** (DIAGRAM w/o UKB; or FinnGen) | No (external standard) | Connects semaglutide / GLP-1 story; metabolic-muscle axis |
| 6 | **Falls** (incident) | Binary | FinnGen (`finn-b-FALL`) | **Zero** | No | Core geriatric outcome; clinical trial relevance |
| 7 | **Frailty index** | Continuous | UKB-derived (Atkins/Hanlon et al.) or GWAS Catalog | Partial | **Decision needed** | Composite geriatric measure; less established GWAS |

---

## 4) Design options

### Option A — External GWAS only (cleanest two-sample MR)

- FinnGen for binary outcomes (hip fracture, falls, T2D)
- DIAGRAM for T2D (non-UKB version if available)
- Timmers et al. or similar for mortality/longevity
- **Pros:** Zero sample overlap; true two-sample; no new GWAS to run
- **Cons:** Cannot BMI-adjust outcomes; limited to available traits; may need OpenGWAS API or local download

### Option B — UKB held-out GWAS (consistent framework)

- Run REGENIE for grip strength, walking pace, mortality, frailty in the **same held-out sample** used for ALST GWAS
- Can apply consistent covariate framework (age, sex, PCs, centre, BMI if desired)
- **Pros:** Consistent pipeline; can BMI-adjust; same covariates
- **Cons:** Need to run new GWAS; ST10 instruments from UKB-PPP → partial sample overlap concern (though different subsample)

### Option C — Hybrid (recommended)

- **Continuous / UKB-specific traits:** Grip strength, walking pace, frailty → UKB held-out REGENIE GWAS
- **Binary clinical endpoints:** Hip fracture, falls, T2D → FinnGen or external consortium (zero overlap, larger case counts for rare outcomes)
- **Mortality:** External (Timmers et al.) preferred; UKB held-out as sensitivity
- **Pros:** Best of both worlds — rigorous zero-overlap for binary outcomes, optimal power for continuous traits
- **Cons:** Slightly more complex methods narrative

---

## 5) Open decisions (to resolve before implementation)

### 5.1 Which outcomes to include?
- [ ] **Core 4:** Grip strength + hip fracture + incident T2D + all-cause mortality
- [ ] **Extended 7:** All of the above + walking pace + falls + frailty
- [ ] **Other subset:** ___

### 5.2 Design choice?
- [ ] Option A (external only)
- [ ] Option B (UKB held-out only)
- [ ] Option C (hybrid — recommended)

### 5.3 BMI adjustment on UKB outcomes?
- [ ] BMI-adjusted (consistent with ALST GWAS estimand)
- [ ] Unadjusted (avoids collider bias concerns for some outcomes)
- [ ] Both (primary unadjusted, sensitivity BMI-adjusted)

### 5.4 Which proteins to carry forward?
- [ ] (a) All ALST Bonferroni proteins with ST10 instruments (~1,149)
- [ ] (b) Only ALST MR-significant proteins (FDR < 0.05 in ST10 MR, ~180)
- [ ] (c) Triangulated hits (PWAS + MR + STEP concordant)
- [ ] Multiple panels: full set as discovery, triangulated as primary

### 5.5 FinnGen access
- [ ] Via OpenGWAS API (as in CKD pipeline — `finn-b-*` IDs)
- [ ] Download summary stats locally from FinnGen data freeze
- [ ] Both (API for MR, local as backup)

---

## 6) Available resources

### OpenGWAS IDs (candidate, to verify)

| Outcome | OpenGWAS ID (candidate) | N / N_cases | Reference |
|---------|------------------------|-------------|-----------|
| Hip fracture | `finn-b-HIP_FRACTURE` or `finn-b-S14_HIPFX` | FinnGen R10+ | FinnGen |
| Falls | `finn-b-FALL` | FinnGen R10+ | FinnGen |
| T2D | `ebi-a-GCST006867` (DIAGRAM 2018) | ~898K (74K cases) | Mahajan et al. |
| T2D (FinnGen) | `finn-b-E4_DM2` | FinnGen R10+ | FinnGen |
| Longevity/mortality | `ieu-b-104` (parental lifespan) | ~1M | Timmers et al. 2019 |
| Grip strength | `ieu-b-4864` or similar | ~360K (UKB-based) | Need non-UKB or held-out |
| Walking pace | — | UKB only | Need held-out GWAS |

### Existing pipeline components
- ST10 cis-pQTL extraction: `mr_st10_cis_to_alst.R` (adapt for new outcomes)
- OpenGWAS API MR: `twosampleMR_cis_pqtl_finnCkd.R` (CKD pipeline, reusable pattern)
- REGENIE pipeline: existing infrastructure for held-out GWAS
- deCODE instruments: `mr_decode_cis_to_alst.R` (adapt for new outcomes)

---

## 7) Implementation plan (once decisions are made)

1. **Lock outcome list and design** (this document)
2. **For UKB outcomes (if applicable):** Define phenotypes, run REGENIE in held-out sample
3. **For external outcomes:** Verify OpenGWAS IDs, test API access, or download locally
4. **Build generic MR script:** Parameterize `mr_st10_cis_to_outcomes.R` to accept any outcome GWAS
5. **Run MR:** ST10 instruments → each outcome; save per-outcome results
6. **Merge + visualize:** Forest plots / heatmaps of protein → outcome MR across all endpoints
7. **Sensitivity:** Repeat with deCODE instruments for cross-validation
8. **Update methods doc:** Add section 12+ to `METHODS_GWAS_ALST.md`

---

## 8) Journal framing

**Nature Medicine / Lancet Diabetes narrative:**
> "Proteogenomic triangulation identifies circulating proteins causally linked to lean mass, with downstream Mendelian randomization demonstrating that these same proteins influence clinically relevant sarcopenia endpoints including grip strength, hip fracture risk, and type 2 diabetes — outcomes directly modifiable by GLP-1 receptor agonists."

The protein → ALST → clinical endpoint chain, combined with semaglutide STEP trial concordance, creates a compelling drug-target discovery / repurposing story that fits squarely in the scope of both journals.

---

*End. Resolve open decisions in section 5, then proceed to implementation.*
