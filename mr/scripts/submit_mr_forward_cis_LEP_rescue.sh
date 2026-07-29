#!/bin/bash
#SBATCH --job-name=mr_lep_rescue
#SBATCH --partition=short
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=logs/mr_lep_rescue_%j.out
#SBATCH --error=logs/mr_lep_rescue_%j.err


# Resolve all input/output paths through the repository configuration.
source "${ALST_REPO:-.}/config/config.sh"

set -euo pipefail

if [ -z "${OPENGWAS_JWT:-}" ]; then
  echo "ERROR: OPENGWAS_JWT is not set." >&2
  exit 1
fi

alst_load_r

SCRIPT_DIR="${ALST_REPO}/mr/scripts"

echo "=== LEP rescue: palindromic + deCODE sensitivity ==="
echo "Start: $(date)"

Rscript "${SCRIPT_DIR}/mr_forward_cis_LEP_rescue.R"

echo ""
echo "=== Finished: $(date) ==="
