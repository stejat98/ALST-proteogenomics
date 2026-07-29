## Central path and parameter configuration for the ALST proteogenomics pipeline.
##
## Every analysis script in this repository begins with
##
##     source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))
##
## so run scripts from the repository root, or export ALST_REPO=/path/to/repo.
##
## Cluster-specific and controlled-access inputs are read from environment
## variables. Copy config/config.example.sh, edit it for your environment, and
## source it before running anything. The defaults below are the paths used for
## the original analysis on the HMS O2 cluster; they are retained so that the
## published run is exactly reproducible, but they will not exist elsewhere.

env_path <- function(var, default) {
  v <- Sys.getenv(var, "")
  if (nzchar(v)) v else default
}

# --- Repository layout (self-contained; no configuration needed) --------------

ALST_REPO   <- normalizePath(Sys.getenv("ALST_REPO", "."), mustWork = FALSE)
RESULTS_DIR <- env_path("ALST_RESULTS_DIR", file.path(ALST_REPO, "results"))
FIGURES_DIR <- env_path("ALST_FIGURES_DIR", file.path(ALST_REPO, "figures", "output"))
DATA_DIR    <- env_path("ALST_DATA_DIR",    file.path(ALST_REPO, "data"))
REF_DIR     <- file.path(DATA_DIR, "reference")
# Pre-filtered chromosome 22 SNP lists for the REGENIE step 1 null model,
# produced by gwas_regenie/scripts/prefilter_snps.sh.
FILTERED_SNPS_DIR <- env_path("ALST_FILTERED_SNPS_DIR",
                              file.path(ALST_REPO, "filtered_snps"))

# Externally downloaded summary statistics (see data/README.md).
FINNGEN_DIR <- file.path(DATA_DIR, "finngen_r10")

# --- Reference files tracked in this repository -------------------------------

# Olink assay index -> "GENE;description" (UK Biobank data-coding 143). The
# `protein_x.N` identifiers used throughout the pipeline are these coding values.
CODING143     <- env_path("ALST_CODING143", file.path(REF_DIR, "coding143.tsv"))
# GENCODE v44 GRCh38 protein-coding gene coordinates, for cis-window definition.
GENCODE_GENES <- env_path("ALST_GENCODE_GENES",
                          file.path(REF_DIR, "gencode_v44_hg38_protein_coding_genes.tsv"))

# --- Third-party summary statistics (download; see data/README.md) ------------

# Sun et al. Nature 2023 UKB-PPP Supplementary Table 10 (cis-pQTLs).
ST10_FILE <- env_path("ALST_ST10_XLSX",
                      file.path(DATA_DIR, "external", "41586_2023_6592_MOESM3_ESM.xlsx"))
# deCODE (Ferkingstad et al. Nat Genet 2021) SomaScan pQTL summary statistics.
DECODE_DIR <- env_path("ALST_DECODE_DIR",
                       "/n/groups/patel/IGLOO/DECODE/pQTL/final_somascan_smp")

# STEP 1 / STEP 2 semaglutide trial proteomics (per-protein log2 fold changes).
STEP1_CSV <- env_path("ALST_STEP1_CSV", "/n/groups/patel/sivateja/STEP1_merged_results.csv")
STEP2_CSV <- env_path("ALST_STEP2_CSV", "/n/groups/patel/sivateja/STEP2_merged_results.csv")

# Full DrugBank release (XML), for the PROC / ITIH3 target screen.
DRUGBANK_XML <- env_path("ALST_DRUGBANK_XML",
                         file.path(DATA_DIR, "external", "full_drug_bank_database.xml"))

# Bidirectional BMI / HbA1c MR supplementary tables, used only by the quadrant
# figures. Produced by the companion MAP-D pipeline (github.com/stejat98/MAP-D).
MR_TABLE_DIR <- env_path("ALST_MR_TABLE_DIR",
                         "/n/groups/patel/sivateja/regenie_pipeline/results/twosampleMR/supplemental_tables")

# --- UK Biobank controlled-access inputs (individual level; never committed) --

# REGENIE working tree: <REGENIE_SCRATCH>/<pheno>/<stratum>/step{1,2}/
REGENIE_SCRATCH    <- env_path("ALST_REGENIE_SCRATCH", "/n/scratch/users/s/st320/regenie")
# REGENIE input tree written by gwas_regenie/scripts/generate_inputs.R
REGENIE_INPUTS_DIR <- env_path("ALST_REGENIE_INPUTS", "/n/groups/patel/sivateja/regenie_pipeline/inputs")
# UK Biobank imputed genotypes in PLINK BED format, one set per chromosome.
UKB_GWAS_DIR       <- env_path("ALST_UKB_GWAS_DIR", "/n/groups/patel/IGLOO/UKB/gwas")
# Non-imputed (directly genotyped) calls, used for the REGENIE step 1 null model.
UKB_GENO_DIR       <- env_path("ALST_UKB_GENO_DIR",
                               "/n/no_backup2/patel/uk_biobank/ukb_genetics/22881")
# UK Biobank main phenotype table (contains DEXA field f.23129 for ALST).
UKB_MAIN_FST       <- env_path("ALST_UKB_MAIN_FST",
                               "/n/no_backup2/patel/uk_biobank/main_data_34521/ukb34521.fst")
# EIDs of participants with Olink proteomics; defines the split-sample design.
OLINK_EIDS_RDS     <- env_path("ALST_OLINK_EIDS",
                               "/n/groups/patel/sivateja/olink_eids_for_proteins_gwas.RDS")
# Rewritten copy produced by gwas_regenie/scripts/fix_eids_rds.R.
OLINK_EIDS_FIXED_RDS <- env_path(
  "ALST_OLINK_EIDS_FIXED",
  sub("\\.RDS$", "_fixed.RDS", OLINK_EIDS_RDS))

# Analysis-ready UK Biobank proteomics + covariate tables (PWAS inputs).
PEWAS_DIR         <- env_path("ALST_PEWAS_DIR", "/n/groups/patel/sivateja/UKB/PEWAS_results")
PEWAS_DATA_RDS    <- env_path("ALST_PEWAS_DATA_RDS",
                              file.path(PEWAS_DIR, "data_plus_GLP_complications_glycemic_status_HbA1c_adjusted.RDS"))
REVERSE_PEWAS_CSV <- env_path("ALST_REVERSE_PEWAS_CSV",
                              file.path(PEWAS_DIR, "Reverse_PEWAS_all_phenotypes_all_strata.csv"))
PROTEIN_ANNOT_CSV <- env_path("ALST_PROTEIN_ANNOT_CSV",
                              "/n/groups/patel/sivateja/UKB/merged_validated_proteins_w_EntrezGeneSymbol_w_protein_var_code_UKB.csv")
# Shared PEWAS regression helpers and covariate definitions (MAP-D repository).
PEWAS_FUNCTIONS_R <- env_path("ALST_PEWAS_FUNCTIONS_R",
                              "/n/groups/patel/sivateja/MAP-D/src/cardiometabolic_Linear_reg_INRT_Baseline_PEWAS_Functions_Script.R")
ADJUSTMENTS_RDATA <- env_path("ALST_ADJUSTMENTS_RDATA",
                              "/home/st320/UKB_PEWAS/adjustments_survival_analysis.Rdata")

# --- Analysis parameters (shared across MR tiers) -----------------------------

CIS_WINDOW <- 1e6     # +/- 1 Mb around the TSS defines the cis region
P_THRESH   <- 5e-8    # primary instrument threshold
P_FALLBACK <- 5e-6    # relaxed threshold when no instrument meets P_THRESH
CLUMP_R2   <- 0.001   # LD clumping r2 (OpenGWAS EUR panel)
CLUMP_KB   <- 10000   # LD clumping window, kb
PRUNE_KB   <- 500     # distance-based pruning window for deCODE instruments

# --- Library path and helpers -------------------------------------------------

# Colon-separated extra R library trees, e.g. ALST_R_LIBS=/n/groups/patel/R_libs
local({
  extra <- Sys.getenv("ALST_R_LIBS", "")
  if (nzchar(extra)) .libPaths(c(strsplit(extra, ":", fixed = TRUE)[[1]], .libPaths()))
})

dir.create(RESULTS_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURES_DIR, recursive = TRUE, showWarnings = FALSE)

## Stop with an actionable message when a required input is absent.
require_input <- function(path, what = "input") {
  if (!file.exists(path)) {
    stop(sprintf("Missing %s: %s\nSee data/README.md and config/config.example.sh.",
                 what, path), call. = FALSE)
  }
  path
}

## OpenGWAS API token, needed for LD clumping and the PheWAS safety scan.
check_opengwas_jwt <- function() {
  if (!nzchar(Sys.getenv("OPENGWAS_JWT", ""))) {
    stop("OPENGWAS_JWT is not set. Register at https://api.opengwas.io/ and ",
         "export OPENGWAS_JWT before running.", call. = FALSE)
  }
}
