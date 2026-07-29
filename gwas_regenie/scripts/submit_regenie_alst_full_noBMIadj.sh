#!/bin/bash
# ALST GWAS sensitivity analysis: NO BMI adjustment in covariates.
# Generates new inputs (covar.txt without BMI), writes to a separate input tree
# and routes REGENIE outputs to a distinct scratch directory so the primary
# BMI-adjusted results are untouched.
#
# Usage: sbatch scripts/submit_regenie_alst_full_noBMIadj.sh
#
# Resume (skip input regeneration, keep existing step1/2):
#   sbatch --export=ALL,REGENIE_RESUME_ALST_NOBMI=1 scripts/submit_regenie_alst_full_noBMIadj.sh

#SBATCH --job-name=ALST_noBMIadj
#SBATCH --partition=long
#SBATCH --time=10-00:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=50G
#SBATCH --output=logs/regenie_ALST_full_noBMIadj_%j.out
#SBATCH --error=logs/regenie_ALST_full_noBMIadj_%j.err


# Resolve all input/output paths through the repository configuration.
source "${ALST_REPO:-.}/config/config.sh"

set -euo pipefail

SCRIPT_DIR="${ALST_REPO}/gwas_regenie/scripts"
REGENIE_RUN="${SCRIPT_DIR}/run_regenie_array.sh"
PIPE="${ALST_REPO}"

# Separate input and output trees so we never overwrite BMI-adjusted files
INPUT_NOBMI="${PIPE}/inputs_ALST_noBMIadj"
SCRATCH_NOBMI="${ALST_REGENIE_SCRATCH}_ALST_noBMIadj"

REGENIE_RESUME_ALST_NOBMI="${REGENIE_RESUME_ALST_NOBMI:-0}"
if [ "$REGENIE_RESUME_ALST_NOBMI" = "1" ]; then
  export REGENIE_SKIP_SCRATCH_RESET=1
  export REGENIE_ALST_SKIP_INPUT_REGEN=1
  export REGENIE_STEP2_RESUME=1
fi

alst_load_r

cd "${PIPE}"

# Tell generate_inputs.R to write to the separate tree and skip BMI for ALST
export REGENIE_ONLY_STRATUM=full
export REGENIE_SKIP_PROTEINS=1
export REGENIE_ONLY_HALLMARKS=ALST
export ALST_SKIP_BMI_COVAR=1
export REGENIE_INPUT_OUTPUT_BASE="${INPUT_NOBMI}"

# Tell run_regenie_array.sh to read from / write to the separate trees
export REGENIE_INPUT_ROOT="${INPUT_NOBMI}"
export REGENIE_OUTPUT_ROOT="${SCRATCH_NOBMI}"

# --- Step 1: Generate inputs (covar.txt without BMI) ---
if [ "${REGENIE_ALST_SKIP_INPUT_REGEN:-0}" = "1" ]; then
  echo "=== 1) Skipping generate_inputs.R (resume mode) ==="
else
  echo "=== 1) Regenerate inputs (ALST covar WITHOUT BMI) ==="
  Rscript "${SCRIPT_DIR}/generate_inputs.R"
fi

# --- Step 2: Reset or keep scratch ---
if [ "${REGENIE_SKIP_SCRATCH_RESET:-0}" = "1" ]; then
  echo ""
  echo "=== 2) Keeping existing scratch (resume mode) ==="
  mkdir -p "${SCRATCH_NOBMI}/ALST/full/step1" "${SCRATCH_NOBMI}/ALST/full/step2"
else
  echo ""
  echo "=== 2) Clean scratch for unadjusted ALST ==="
  rm -rf "${SCRATCH_NOBMI}/ALST"
  mkdir -p "${SCRATCH_NOBMI}/ALST/full/step1" "${SCRATCH_NOBMI}/ALST/full/step2"
fi

# --- Step 3: Run REGENIE ---
echo ""
echo "=== 3) Run REGENIE step 1 + step 2 (full | hallmarks_heldout | ALST — no BMI covar) ==="
bash "${REGENIE_RUN}" full hallmarks_heldout ALST

echo ""
echo "Done. Unadjusted ALST outputs: ${SCRATCH_NOBMI}/ALST/full/step2/"
echo "Primary BMI-adjusted results are untouched."
