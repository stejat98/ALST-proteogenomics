#!/bin/bash
# Template for site-specific configuration.
#
#     cp config/config.example.sh config/config.local.sh
#     $EDITOR config/config.local.sh
#     source config/config.local.sh
#
# config/config.local.sh is git-ignored. Everything set here is picked up by
# config/config.sh and config/config.R.

# Repository root. Required if you run scripts from anywhere but the root.
export ALST_REPO="$(pwd)"

# ---------------------------------------------------------------------------
# 1. UK Biobank controlled-access data (application-specific; not distributable)
# ---------------------------------------------------------------------------

# Main phenotype table, must contain DEXA field 23129 (as column f.23129).
# Any format readable by fst::read_fst().
export ALST_UKB_MAIN_FST=/path/to/ukb_main.fst

# Analysis-ready proteomics + covariate table used by the PWAS: one row per
# participant, Olink NPX columns named protein_x.1 ... protein_x.2923, plus
# age, sex, assessment centre, PC1-PC40, household income, BMI, glycaemic status.
export ALST_PEWAS_DIR=/path/to/pewas_results
export ALST_PEWAS_DATA_RDS="${ALST_PEWAS_DIR}/proteomics_covariates.RDS"

# RDS containing the integer EIDs of participants with Olink measurements.
# This defines the split-sample design: PWAS and pQTL GWAS run inside this set,
# the ALST GWAS runs in its complement.
export ALST_OLINK_EIDS=/path/to/olink_eids.RDS

# UK Biobank imputed genotypes, PLINK BED/BIM/FAM, one set per chromosome.
export ALST_UKB_GWAS_DIR=/path/to/ukb/genotypes

# Olink assay annotation (index -> gene symbol / UniProt).
export ALST_PROTEIN_ANNOT_CSV=/path/to/olink_annotation.csv

# Shared PEWAS regression helpers (github.com/stejat98/MAP-D).
export ALST_PEWAS_FUNCTIONS_R=/path/to/MAP-D/src/cardiometabolic_Linear_reg_INRT_Baseline_PEWAS_Functions_Script.R
export ALST_ADJUSTMENTS_RDATA=/path/to/adjustments_survival_analysis.Rdata

# ---------------------------------------------------------------------------
# 2. Scratch space for REGENIE (needs ~1 TB for a genome-wide run)
# ---------------------------------------------------------------------------

export ALST_REGENIE_SCRATCH=/path/to/scratch/regenie
export ALST_REGENIE_INPUTS=/path/to/regenie_inputs

# ---------------------------------------------------------------------------
# 3. Third-party summary statistics (public; see data/README.md for downloads)
# ---------------------------------------------------------------------------

# deCODE SomaScan pQTLs, one gzipped file per aptamer.
export ALST_DECODE_DIR=/path/to/decode/pqtl

# UKB-PPP Supplementary Table 10 (Sun et al. Nature 2023).
export ALST_ST10_XLSX="${ALST_REPO}/data/external/41586_2023_6592_MOESM3_ESM.xlsx"

# STEP 1 / STEP 2 semaglutide trial proteomics.
export ALST_STEP1_CSV=/path/to/STEP1_merged_results.csv
export ALST_STEP2_CSV=/path/to/STEP2_merged_results.csv

# ---------------------------------------------------------------------------
# 4. Software
# ---------------------------------------------------------------------------

export REGENIE_BIN=regenie          # v3.x
export PLINK_BIN=plink              # v1.9b7.7
export ALST_R_MODULES="gcc/14.2.0 R/4.4.2"
export ALST_R_LIBS=/path/to/R_libs  # colon-separated, prepended to .libPaths()

# OpenGWAS API token: required for LD clumping (tier 1 MR) and the PheWAS
# safety scan. Register at https://api.opengwas.io/.
export OPENGWAS_JWT=
