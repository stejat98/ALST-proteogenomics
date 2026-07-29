#!/bin/bash
# Regenerate full-stratum ALST REGENIE inputs with BMI in covar.txt, wipe prior ALST
# REGENIE outputs on scratch (null model depends on covariates), and submit one long job.
#
# Usage: sbatch scripts/submit_regenie_alst_full_bmiadj.sh
# Or (login node, interactive): bash scripts/submit_regenie_alst_full_bmiadj.sh
#
# Resume without wiping multi-day step 1+2 work (skip R, keep scratch, skip done chromosomes):
#   sbatch --export=ALL,REGENIE_RESUME_ALST_BMIADJ=1 scripts/submit_regenie_alst_full_bmiadj.sh

#SBATCH --job-name=regenie_ALST_BMIadj
#SBATCH --partition=long
#SBATCH --time=10-00:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=50G
#SBATCH --output=logs/regenie_ALST_full_BMIadj_%j.out
#SBATCH --error=logs/regenie_ALST_full_BMIadj_%j.err


# Resolve all input/output paths through the repository configuration.
source "${ALST_REPO:-.}/config/config.sh"

set -euo pipefail

SCRIPT_DIR="${ALST_REPO}/gwas_regenie/scripts"
REGENIE_RUN="${SCRIPT_DIR}/run_regenie_array.sh"
SCRATCH_ALST="${ALST_REGENIE_SCRATCH}/ALST/full"

# Set by: sbatch --export=ALL,REGENIE_RESUME_ALST_BMIADJ=1 ...
REGENIE_RESUME_ALST_BMIADJ="${REGENIE_RESUME_ALST_BMIADJ:-0}"
if [ "$REGENIE_RESUME_ALST_BMIADJ" = "1" ]; then
  export REGENIE_SKIP_SCRATCH_RESET=1
  export REGENIE_ALST_SKIP_INPUT_REGEN=1
  export REGENIE_STEP2_RESUME=1
fi

alst_load_r
# fst needed if f.23129 is merged from ukb34521.fst inside generate_inputs.R

cd "${ALST_REPO}"

export REGENIE_ONLY_STRATUM=full
export REGENIE_SKIP_PROTEINS=1
export REGENIE_ONLY_HALLMARKS=ALST

if [ "${REGENIE_ALST_SKIP_INPUT_REGEN:-0}" = "1" ]; then
  echo "=== 1) Skipping generate_inputs.R (REGENIE_ALST_SKIP_INPUT_REGEN=1) ==="
else
  echo "=== 1) Regenerate inputs (ALST covar includes BMI) ==="
  Rscript "${SCRIPT_DIR}/generate_inputs.R"
fi

if [ "${REGENIE_SKIP_SCRATCH_RESET:-0}" = "1" ]; then
  echo ""
  echo "=== 2) Skipping scratch reset (REGENIE_SKIP_SCRATCH_RESET=1) — existing ALST step1/2 kept ==="
  mkdir -p "${SCRATCH_ALST}/step1" "${SCRATCH_ALST}/step2"
else
  echo ""
  echo "=== 2) Remove prior ALST full-stratum REGENIE outputs (step1 covariates changed) ==="
  rm -rf "${SCRATCH_ALST}"
  mkdir -p "${SCRATCH_ALST}"
fi

echo ""
echo "=== 3) Run REGENIE step 1 + step 2 (full | hallmarks_heldout | ALST) ==="
bash "${REGENIE_RUN}" full hallmarks_heldout ALST

echo ""
echo "Done. Outputs under ${SCRATCH_ALST}/step1 and .../step2"
