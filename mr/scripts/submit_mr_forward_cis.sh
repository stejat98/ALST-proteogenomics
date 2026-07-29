#!/bin/bash
#SBATCH --job-name=mr_fwd_cis
#SBATCH --partition=short
#SBATCH --time=6:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --output=logs/mr_forward_cis_%j.out
#SBATCH --error=logs/mr_forward_cis_%j.err


# Resolve all input/output paths through the repository configuration.
source "${ALST_REPO:-.}/config/config.sh"

set -euo pipefail

if [ -z "${OPENGWAS_JWT:-}" ]; then
  echo "ERROR: OPENGWAS_JWT is not set." >&2
  exit 1
fi

alst_load_r

SCRIPT_DIR="${ALST_REPO}/mr/scripts"

echo "=== MR forward CIS: all proteins → ALST ==="
echo "Start: $(date)"

Rscript "${SCRIPT_DIR}/mr_forward_cis_pqtl_alst.R"

echo ""
echo "=== Finished: $(date) ==="
