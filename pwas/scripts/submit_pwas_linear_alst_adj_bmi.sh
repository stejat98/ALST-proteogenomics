#!/bin/bash
#SBATCH --job-name=pwas_ALST_lin
#SBATCH --partition=short
#SBATCH --time=11:59:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/pwas_linear_alst_adj_bmi_%j.out
#SBATCH --error=logs/pwas_linear_alst_adj_bmi_%j.err


# Resolve all input/output paths through the repository configuration.
source "${ALST_REPO:-.}/config/config.sh"

set -euo pipefail

module load gcc/14.2.0
alst_load_r


cd "${ALST_REPO}"

echo "Job ID: ${SLURM_JOB_ID:-local}"
date
echo "Linear EWAS: ALST ~ validated proteins + adjustments (incl. BMI)"

Rscript scripts/pwas_linear_alst_adj_bmi.R

echo "Finished"
date
