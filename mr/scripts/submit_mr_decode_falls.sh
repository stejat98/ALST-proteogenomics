#!/bin/bash
#SBATCH --job-name=mr_falls
#SBATCH --partition=short
#SBATCH --time=06:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/mr_falls_%j.out
#SBATCH --error=logs/mr_falls_%j.err


# Resolve all input/output paths through the repository configuration.
source "${ALST_REPO:-.}/config/config.sh"

set -euo pipefail

alst_load_r


SCRIPT_DIR="${ALST_REPO}/mr/scripts"
mkdir -p "${ALST_RESULTS_DIR}/mr_decode_fracture_falls"

echo "Job ID: $SLURM_JOB_ID"
echo "Started: $(date)"
echo ""

Rscript "${SCRIPT_DIR}/mr_decode_to_fracture_falls.R"

echo ""
echo "Finished: $(date)"
