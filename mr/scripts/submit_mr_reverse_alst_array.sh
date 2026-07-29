#!/bin/bash
#SBATCH --job-name=mr_rev_alst
#SBATCH --partition=short
#SBATCH --time=6:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --array=1-7
#SBATCH --output=logs/mr_reverse_%A_%a.out
#SBATCH --error=logs/mr_reverse_%A_%a.err


# Resolve all input/output paths through the repository configuration.
source "${ALST_REPO:-.}/config/config.sh"

set -euo pipefail

if [ -z "${OPENGWAS_JWT:-}" ]; then
  echo "ERROR: OPENGWAS_JWT is not set." >&2
  exit 1
fi

alst_load_r

SCRIPT_DIR="${ALST_REPO}/mr/scripts"
GENES=(ACAN FGF21 GDF15 GHR IGFBP2 IGFBP3 LEP)

IDX=$((SLURM_ARRAY_TASK_ID - 1))
GENE="${GENES[$IDX]}"

echo "=== Reverse MR: ALST → ${GENE} (array task ${SLURM_ARRAY_TASK_ID}) ==="
echo "Start: $(date)"

Rscript "${SCRIPT_DIR}/mr_reverse_alst_to_protein.R" "${GENE}"

echo ""
echo "=== Finished: $(date) ==="
