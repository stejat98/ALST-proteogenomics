#!/bin/bash
#SBATCH --job-name=mr_st10_alst
#SBATCH --partition=short
#SBATCH --time=4:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --output=logs/mr_st10_cis_to_alst_%j.out
#SBATCH --error=logs/mr_st10_cis_to_alst_%j.err


# Resolve all input/output paths through the repository configuration.
source "${ALST_REPO:-.}/config/config.sh"

set -euo pipefail

alst_load_r

SCRIPT_DIR="${ALST_REPO}/mr/scripts"

echo "=== MR: UKB-PPP ST10 cis-pQTL → ALST (BMI-adj) ==="
echo "Start: $(date)"

# MR_RESTRICT_BONF=1 → only ALST Bonferroni proteins (default)
# MR_RESTRICT_BONF=0 → all proteins with ST10 cis instruments
export MR_RESTRICT_BONF=1

Rscript "${SCRIPT_DIR}/mr_st10_cis_to_alst.R"

echo ""
echo "=== Finished: $(date) ==="
