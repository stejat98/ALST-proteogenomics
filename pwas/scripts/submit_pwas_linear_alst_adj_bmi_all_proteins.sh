#!/bin/bash
#SBATCH --job-name=pwas_ALST_all
#SBATCH --partition=short
# ~2h reached ~40% of 2924 proteins (job 37516064); allow full pass + buffer.
#SBATCH --time=12:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/pwas_linear_alst_allprots_%j.out
#SBATCH --error=logs/pwas_linear_alst_allprots_%j.err


# Resolve all input/output paths through the repository configuration.
source "${ALST_REPO:-.}/config/config.sh"

set -euo pipefail

module load gcc/14.2.0
alst_load_r


cd "${ALST_REPO}"

echo "Job ID: ${SLURM_JOB_ID:-local}"
date
echo "Linear EWAS: ALST ~ ALL protein_x.* + adjustments (incl. BMI)"

Rscript scripts/pwas_linear_alst_adj_bmi_all_proteins.R

echo "Finished"
date
