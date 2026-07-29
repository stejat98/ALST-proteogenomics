#!/bin/bash
#SBATCH --job-name=mr_rev_mstn
#SBATCH --partition=short
#SBATCH --time=4:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --output=logs/mr_reverse_mstn_%j.out
#SBATCH --error=logs/mr_reverse_mstn_%j.err


# Resolve all input/output paths through the repository configuration.
source "${ALST_REPO:-.}/config/config.sh"

set -euo pipefail

PIPE=${ALST_REPO}
if [ -z "${OPENGWAS_JWT:-}" ] && [ -f "$PIPE/.secrets/opengwas_jwt" ]; then
  OPENGWAS_JWT=$(tr -d '\r\n' < "$PIPE/.secrets/opengwas_jwt")
  export OPENGWAS_JWT
fi

alst_load_r

SCRIPT_DIR="${ALST_REPO}/mr/scripts"
OUT_DIR="${ALST_RESULTS_DIR}/mr_reverse_alst_to_mstn"
mkdir -p "${OUT_DIR}"

echo "=== Reverse MR: ALST → MSTN/GDF8 (deCODE two-sample) ==="
echo "Start: $(date)"

Rscript "${SCRIPT_DIR}/mr_reverse_alst_to_mstn_decode.R"

echo ""
echo "=== Finished: $(date) ==="
