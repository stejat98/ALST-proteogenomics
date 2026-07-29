#!/bin/bash
#SBATCH --job-name=alst_pwas_all
#SBATCH --partition=short
#SBATCH --time=10:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --output=logs/pwas_alst_all_%j.out
#SBATCH --error=logs/pwas_alst_all_%j.err


# Resolve all input/output paths through the repository configuration.
source "${ALST_REPO:-.}/config/config.sh"

set -euo pipefail

alst_load_r

SCRIPT_DIR="${ALST_REPO}/mr/scripts"

echo "=== ALST PWAS: all ~2923 Olink proteins ==="
echo "Covariates: age, sex, centre, PCs 1-40, income, BMI, GlycemicStatus"
echo "Start: $(date)"

Rscript "${SCRIPT_DIR}/pwas_alst_all_proteins.R"

echo ""
echo "=== Finished: $(date) ==="
