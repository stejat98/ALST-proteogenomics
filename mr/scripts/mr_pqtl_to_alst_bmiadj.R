#!/usr/bin/env Rscript

# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

stop(
  "mr_pqtl_to_alst_bmiadj.R was replaced by separate jobs:\n\n",
  "  1) Forward (cis protein → ALST), all genes in one run:\n",
  "       Rscript alst_paper/scripts/mr_forward_cis_pqtl_alst.R\n",
  "       sbatch alst_paper/scripts/submit_mr_forward_cis.sh\n\n",
  "  2) Reverse (cis ALST → protein), seven jobs:\n",
  "       Rscript alst_paper/scripts/mr_reverse_alst_to_protein.R <GENE>\n",
  "       sbatch alst_paper/scripts/submit_mr_reverse_alst_array.sh    # SBATCH array 1–7\n\n",
  "Shared helpers: alst_paper/scripts/mr_alst_shared.R\n",
  "OPENGWAS_JWT must be set (see submit scripts).\n\n",
  call. = FALSE
)
