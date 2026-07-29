#!/bin/bash
#SBATCH --job-name=mr_decode_alst
#SBATCH --partition=short
#SBATCH --time=6:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --array=1-20
#SBATCH --output=logs/decode_mr_%A_%a.out
#SBATCH --error=logs/decode_mr_%A_%a.err


# Resolve all input/output paths through the repository configuration.
source "${ALST_REPO:-.}/config/config.sh"

alst_load_r

export MR_RESTRICT_BONF=1

SCRIPT_DIR="${ALST_REPO}/mr/scripts"
N_CHUNKS=20

Rscript "${SCRIPT_DIR}/mr_decode_cis_to_alst.R" "${SLURM_ARRAY_TASK_ID}" "${N_CHUNKS}"
