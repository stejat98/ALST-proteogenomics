#!/bin/bash
#SBATCH --job-name=alst_fig_v2
#SBATCH --partition=short
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --output=logs/fig_alst_v2_%j.out
#SBATCH --error=logs/fig_alst_v2_%j.err


# Resolve all input/output paths through the repository configuration.
source "${ALST_REPO:-.}/config/config.sh"

set -euo pipefail

alst_load_r

SCRIPT_DIR="${ALST_REPO}/mr/scripts"

echo "=== ALST Quadrant Stacked Figure v2 (full panel) ==="
echo "Start: $(date)"

Rscript "${SCRIPT_DIR}/fig_alst_quadrant_stacked_v2.R"

echo ""
echo "=== Finished: $(date) ==="
