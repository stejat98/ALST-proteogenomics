#!/bin/bash
# Central path configuration for shell/SLURM entry points.
#
# Sourced by the submit_*.sh scripts as
#     source "${ALST_REPO:-.}/config/config.sh"
#
# Every value falls back to the path used for the original run on the HMS O2
# cluster, so the published analysis stays reproducible; override them with the
# environment variables documented in config/config.example.sh.

ALST_REPO="${ALST_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
export ALST_REPO

export ALST_RESULTS_DIR="${ALST_RESULTS_DIR:-${ALST_REPO}/results}"
export ALST_FIGURES_DIR="${ALST_FIGURES_DIR:-${ALST_REPO}/figures/output}"
export ALST_DATA_DIR="${ALST_DATA_DIR:-${ALST_REPO}/data}"
export ALST_LOG_DIR="${ALST_LOG_DIR:-${ALST_REPO}/logs}"
# Pre-filtered chromosome 22 SNP lists for the REGENIE step 1 null model,
# produced by gwas_regenie/scripts/prefilter_snps.sh. Large and derived, so kept
# out of git; point this at an existing copy to skip regenerating them.
export ALST_FILTERED_SNPS_DIR="${ALST_FILTERED_SNPS_DIR:-${ALST_REPO}/filtered_snps}"

# Cluster / controlled-access inputs (see config/config.example.sh).
export ALST_REGENIE_SCRATCH="${ALST_REGENIE_SCRATCH:-/n/scratch/users/s/st320/regenie}"
export ALST_REGENIE_INPUTS="${ALST_REGENIE_INPUTS:-/n/groups/patel/sivateja/regenie_pipeline/inputs}"
export ALST_UKB_GWAS_DIR="${ALST_UKB_GWAS_DIR:-/n/groups/patel/IGLOO/UKB/gwas}"
export ALST_UKB_GENO_DIR="${ALST_UKB_GENO_DIR:-/n/no_backup2/patel/uk_biobank/ukb_genetics/22881}"
export ALST_UKB_MAIN_FST="${ALST_UKB_MAIN_FST:-/n/no_backup2/patel/uk_biobank/main_data_34521/ukb34521.fst}"
export ALST_OLINK_EIDS="${ALST_OLINK_EIDS:-/n/groups/patel/sivateja/olink_eids_for_proteins_gwas.RDS}"
export ALST_PEWAS_DIR="${ALST_PEWAS_DIR:-/n/groups/patel/sivateja/UKB/PEWAS_results}"
export ALST_DECODE_DIR="${ALST_DECODE_DIR:-/n/groups/patel/IGLOO/DECODE/pQTL/final_somascan_smp}"
export ALST_STEP1_CSV="${ALST_STEP1_CSV:-/n/groups/patel/sivateja/STEP1_merged_results.csv}"
export ALST_STEP2_CSV="${ALST_STEP2_CSV:-/n/groups/patel/sivateja/STEP2_merged_results.csv}"

# Software. REGENIE and PLINK must be on PATH, or set these to absolute paths.
export REGENIE_BIN="${REGENIE_BIN:-regenie}"
export PLINK_BIN="${PLINK_BIN:-plink}"

# Conda environment providing REGENIE. ALST_CONDA_HOME only needs setting when
# $HOME is not writable from compute nodes (conda insists on writing there).
export ALST_CONDA_ROOT="${ALST_CONDA_ROOT:-/n/groups/patel/sivateja/.conda}"
export ALST_CONDA_ENV="${ALST_CONDA_ENV:-${ALST_CONDA_ROOT}/envs/regenie_env}"
export ALST_CONDA_HOME="${ALST_CONDA_HOME:-$HOME}"

# R module and library trees. Adjust for your site's module system.
export ALST_R_MODULES="${ALST_R_MODULES:-gcc/14.2.0 R/4.4.2}"
export ALST_R_LIBS="${ALST_R_LIBS:-/n/groups/patel/R_libs:/n/groups/patel/sivateja/R_libs}"
export R_LIBS_USER="${R_LIBS_USER:-${ALST_R_LIBS}}"

mkdir -p "${ALST_RESULTS_DIR}" "${ALST_FIGURES_DIR}" "${ALST_LOG_DIR}"

# Load the R module when running under a module-based scheduler.
alst_load_r() {
  # shellcheck disable=SC2086
  module load ${ALST_R_MODULES} 2>/dev/null || true
}
