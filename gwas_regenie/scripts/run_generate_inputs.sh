#!/bin/bash
#SBATCH -c 4
#SBATCH -t 4:00:00
#SBATCH --mem=100G
#SBATCH -p short
#SBATCH -o ${ALST_REPO}/slurm/generate_inputs_%j.out

# Run generate_inputs.R on a compute node with more memory


# Resolve all input/output paths through the repository configuration.
source "${ALST_REPO:-.}/config/config.sh"

alst_load_r

cd "${ALST_REPO}"

Rscript regenie_pipeline/scripts/generate_inputs.R 2>&1 | tee regenie_pipeline/generate_inputs.log

echo "Script completed. Check log file: regenie_pipeline/generate_inputs.log"
