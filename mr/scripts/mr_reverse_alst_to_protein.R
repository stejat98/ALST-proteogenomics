#!/usr/bin/env Rscript
# Single-protein job: reverse cis MR (ALST instruments → protein outcome).


# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

SCRIPT_DIR <- Sys.getenv(
  "MR_ALST_SCRIPT_DIR",
  file.path(ALST_REPO, "mr/scripts")
)
source(file.path(SCRIPT_DIR, "mr_alst_shared.R"))
check_opengwas_jwt()

gene <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(gene) || !nzchar(gene)) {
  stop("Usage: Rscript mr_reverse_alst_to_protein.R <GENE>  e.g. ACAN\n",
       "Known genes: ", paste(PROTEINS$gene, collapse = ", "))
}

gene <- toupper(trimws(gene))
g <- gene
row <- PROTEINS[gene == g]
if (nrow(row) != 1L) {
  stop("Unknown GENE=", g, " — allowed: ", paste(PROTEINS$gene, collapse = ", "))
}
exp_col <- row$exposure[[1]]

OUT_DIR <- file.path(OUT_BASE, "reverse_cis_per_protein", gene)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
safe_gene <- gsub("[^A-Za-z0-9]", "_", gene)
BASENAME <- paste0("mr_alst_to_", safe_gene, "_reverse_cis")

cat("=== Reverse cis MR: ALST → ", gene, " (BMI-adj GWAS on both ends) ===\n", sep = "")
cat("Output:", OUT_DIR, "\n\n")

cat("=== Reading ALST (exposure) GWAS — significant SNPs only ===\n")
fallback_log10p <- -log10(P_FALLBACK)
alst <- read_regenie("ALST", min_log10p = fallback_log10p)
cat("  ALST significant SNPs:", format(nrow(alst), big.mark = ","), "\n")

lab <- ifelse(nchar(gene) > 12, substr(gene, 1L, 12L), gene)
alst_exp_clumped <- build_alst_cis_reverse_instruments(alst, label_suffix = lab)
rm(alst); invisible(gc())

if (is.null(alst_exp_clumped) || nrow(alst_exp_clumped) == 0) {
  cat("ERROR: No ALST reverse instruments.\n")
  quit(status = 1)
}

MR_ALL <- list(); HET_ALL <- list(); PLT_ALL <- list()
STG_ALL <- list(); INST_ALL <- list()

cat("\n", strrep("=", 60), "\nReverse: ALST → ", gene, "\n", strrep("=", 60), "\n", sep = "")

cat("Reading protein GWAS:", exp_col, "(instrument SNPs only)\n")
exp_ss <- read_regenie(exp_col, snp_ids = alst_exp_clumped$SNP)

cat("\n  --- Reverse MR (ALST → ", gene, ") ---\n", sep = "")
rev_out_snps <- exp_ss
if (nrow(rev_out_snps) > 0) {
  rev_out <- format_out(rev_out_snps, gene, exp_col)
  rev_har <- tryCatch(harmonise_data(alst_exp_clumped, rev_out, action = 2),
                      error = function(e) {
                        cat("    Harmonize error:", e$message, "\n")
                        NULL
                      })
  if (!is.null(rev_har) && sum(rev_har$mr_keep) > 0) {
    rev_har <- rev_har[rev_har$mr_keep, ]
    cat("    Harmonized:", nrow(rev_har), "SNPs\n")
    s <- run_mr_suite(rev_har, gene, "cis", "reverse")
    if (!is.null(s$mr) && nrow(s$mr)) {
      MR_ALL[[length(MR_ALL)+1]]     <- s$mr
      if (!is.null(s$het))    HET_ALL[[length(HET_ALL)+1]]   <- s$het
      if (!is.null(s$plt))    PLT_ALL[[length(PLT_ALL)+1]]   <- s$plt
      if (!is.null(s$steiger)) STG_ALL[[length(STG_ALL)+1]]  <- s$steiger
      if (!is.null(s$inst))   INST_ALL[[length(INST_ALL)+1]] <- s$inst
      ivw_row <- s$mr[s$mr$method == "Inverse variance weighted", ]
      if (nrow(ivw_row) > 0) {
        cat(sprintf("    Reverse IVW: b=%.4f p=%.2e nsnp=%d\n",
                    ivw_row$b[1], ivw_row$pval[1], ivw_row$nsnp[1]))
      }
    }
  } else if (!is.null(rev_har)) {
    cat("    No MR-keep SNPs after harmonise.\n")
  }
} else {
  cat("    No protein SNPs matching ALST instruments.\n")
}

rm(exp_ss); invisible(gc())

save_mr_csvs(MR_ALL, HET_ALL, PLT_ALL, STG_ALL, INST_ALL,
             OUT_DIR, BASENAME,
             ivw_fname = paste0(BASENAME, "_IVW_summary.csv"),
             summary_rds = paste0(BASENAME, "_results.rds"))

cat("\n=== Done reverse ALST→", gene, " ===\n", sep = "")
cat("Results:", OUT_DIR, "\n")
