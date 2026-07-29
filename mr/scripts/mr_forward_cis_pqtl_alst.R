#!/usr/bin/env Rscript
# Forward two-sample MR only: cis pQTL (each protein) → BMI-adj ALST (outcome).


# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

SCRIPT_DIR <- Sys.getenv(
  "MR_ALST_SCRIPT_DIR",
  file.path(ALST_REPO, "mr/scripts")
)
source(file.path(SCRIPT_DIR, "mr_alst_shared.R"))
check_opengwas_jwt()

OUT_DIR <- file.path(OUT_BASE, "forward_cis")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
BASENAME <- "mr_pqtl_alst_bmiadj_forward_cis"

cat("=== Forward cis-only MR: protein → ALST (BMI-adj) ===\n")
cat("Output:", OUT_DIR, "\n\n")

cat("=== Reading ALST outcome GWAS ===\n")
alst <- read_regenie("ALST")
cat("  ALST SNPs:", format(nrow(alst), big.mark = ","), "  median N:", median(alst$N), "\n")

MR_ALL   <- list()
HET_ALL  <- list()
PLT_ALL  <- list()
STG_ALL  <- list()
INST_ALL <- list()

for (i in seq_len(nrow(PROTEINS))) {
  gene <- PROTEINS$gene[i]
  exp_col <- PROTEINS$exposure[i]
  cat("\n", strrep("=", 60), "\n", gene, " (", exp_col, ")\n", strrep("=", 60), "\n", sep = "")

  exp_ss <- read_regenie(exp_col)
  cat("  Total exposure SNPs:", format(nrow(exp_ss), big.mark = ","), "\n")

  g <- gene
  cis <- CIS_GENES[gene == g]
  if (nrow(cis) != 1L) stop("CIS_GENES row missing for ", g)

  cat("\n  --- CIS-only (chr", cis$chr, " ±1Mb) ---\n")
  exp_cis <- exp_ss[CHROM == cis$chr & GENPOS >= (cis$tss - CIS_WINDOW) & GENPOS <= (cis$tss + CIS_WINDOW)]
  cat("    cis SNPs:", nrow(exp_cis), "\n")
  exp_cis_sig <- exp_cis[P < P_THRESH]
  thresh_used <- P_THRESH
  if (nrow(exp_cis_sig) == 0) {
    cat("    No cis p<5e-8 — relaxing to p<5e-6\n")
    exp_cis_sig <- exp_cis[P < P_FALLBACK]
    thresh_used <- P_FALLBACK
  }
  cat("    cis significant (p<", thresh_used, "):", nrow(exp_cis_sig), "\n")

  if (nrow(exp_cis_sig) > 0) {
    cis_dat <- format_exp(exp_cis_sig, gene, exp_col, add_chr = TRUE)
    cis_clumped <- openid_clump(cis_dat, paste0(gene, "_cis"))
    cat("    After clump:", nrow(cis_clumped), "\n")

    out_match <- alst[ID %in% cis_clumped$SNP]
    if (nrow(out_match) > 0) {
      out_dat <- format_out(out_match, "ALST_BMIadj", "ALST_BMIadj")
      har_cis <- tryCatch(harmonise_data(cis_clumped, out_dat, action = 2),
                          error = function(e) { cat("    Harmonize error:", e$message, "\n"); NULL })
      if (!is.null(har_cis) && sum(har_cis$mr_keep) > 0) {
        cat("    Harmonized:", sum(har_cis$mr_keep), "SNPs\n")
        s <- run_mr_suite(har_cis, gene, "cis", "forward")
        if (!is.null(s$mr) && nrow(s$mr)) {
          MR_ALL[[length(MR_ALL) + 1]]     <- s$mr
          if (!is.null(s$het))    HET_ALL[[length(HET_ALL) + 1]]   <- s$het
          if (!is.null(s$plt))    PLT_ALL[[length(PLT_ALL) + 1]]   <- s$plt
          if (!is.null(s$steiger)) STG_ALL[[length(STG_ALL) + 1]]  <- s$steiger
          if (!is.null(s$inst))   INST_ALL[[length(INST_ALL)+1]] <- s$inst
          cat("    CIS forward MR:\n")
          for (r in seq_len(nrow(s$mr))) {
            cat(sprintf("      %-25s b=%8.4f se=%8.4f p=%.2e nsnp=%d\n",
                        s$mr$method[r], s$mr$b[r], s$mr$se[r], s$mr$pval[r], s$mr$nsnp[r]))
          }
        }
      }
    } else {
      cat("    No matching outcome SNPs\n")
    }
  } else {
    cat("    SKIP cis: no significant instruments\n")
  }

  rm(exp_ss); invisible(gc())
}

save_mr_csvs(MR_ALL, HET_ALL, PLT_ALL, STG_ALL, INST_ALL,
             OUT_DIR, BASENAME,
             ivw_fname = paste0(BASENAME, "_IVW_summary.csv"),
             summary_rds = paste0(BASENAME, "_results.rds"))

cat("\n=== Done (forward cis) ===\n")
cat("Results:", OUT_DIR, "\n")
