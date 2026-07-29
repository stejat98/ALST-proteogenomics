#!/bin/bash
#SBATCH --job-name=mr_grip
#SBATCH --partition=short
#SBATCH --time=06:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/mr_grip_%j.out
#SBATCH --error=logs/mr_grip_%j.err

# deCODE cis-pQTL → UKB grip strength (ukb-b-10215) via OpenGWAS
# Zero sample overlap: Iceland (deCODE) vs UK (UKB grip strength GWAS)


# Resolve all input/output paths through the repository configuration.
source "${ALST_REPO:-.}/config/config.sh"

set -euo pipefail

alst_load_r


if [ -z "${OPENGWAS_JWT:-}" ]; then
  echo "ERROR: OPENGWAS_JWT not set."
  exit 1
fi

SCRIPT_DIR="${ALST_REPO}/mr/scripts"
mkdir -p "${ALST_RESULTS_DIR}/mr_decode_grip_strength"

echo "Job ID: $SLURM_JOB_ID"
echo "Started: $(date)"
echo ""

Rscript "${SCRIPT_DIR}/mr_decode_to_grip_strength.R"

echo ""
echo "Finished: $(date)"
