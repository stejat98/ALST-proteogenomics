#!/bin/bash
#SBATCH --job-name=mr_clinical
#SBATCH --partition=short
#SBATCH --time=06:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/mr_clinical_%j.out
#SBATCH --error=logs/mr_clinical_%j.err

# ST10 cis-pQTL → FinnGen clinical endpoints MR
# Endpoints: hip fracture, falls, osteoporosis, T2D (all FinnGen R10, zero UKB overlap)
# Proteins: 56 semaglutide-aggravated + 25 triple-concordant + 7 quad-concordant


# Resolve all input/output paths through the repository configuration.
source "${ALST_REPO:-.}/config/config.sh"

set -euo pipefail

alst_load_r


# OpenGWAS JWT — pass via sbatch --export or set here
# Example: sbatch --export=ALL,OPENGWAS_JWT="your_token" submit_mr_clinical_endpoints.sh
if [ -z "${OPENGWAS_JWT:-}" ]; then
  echo "ERROR: OPENGWAS_JWT not set. Pass via --export=ALL,OPENGWAS_JWT=..."
  exit 1
fi

SCRIPT_DIR="${ALST_REPO}/mr/scripts"
OUT_DIR="${ALST_RESULTS_DIR}/mr_clinical_endpoints"
mkdir -p "$OUT_DIR"

echo "Job ID: $SLURM_JOB_ID"
echo "Started: $(date)"
echo "Node: $(hostname)"
echo ""

Rscript "${SCRIPT_DIR}/mr_st10_to_clinical_endpoints.R"

echo ""
echo "Finished: $(date)"
