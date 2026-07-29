#!/usr/bin/env Rscript
# Reverse two-sample MR: ALST (UKB instruments) → MSTN/GDF8 (deCODE outcome).
#
# Exposure: Genome-wide significant ALST GWAS hits from UKB held-out sample
#           (BMI-adjusted REGENIE). Instruments clumped via OpenGWAS LD API.
# Outcome:  deCODE MSTN/Myostatin SomaScan pQTLs (Ferkingstad et al. Nat Genet
#           2021; Iceland N≈35K; GRCh38 positions, matched on rsID).
#
# This is a TRUE two-sample MR: zero sample overlap (UKB vs Iceland).
# Purpose: test whether genetically predicted lean mass causally affects
# circulating MSTN/GDF8, complementing the forward ST10 MR (MSTN→ALST).



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
})

DECODE_MSTN     <- file.path(DECODE_DIR, "Proteomics_SMP_PC0_14583_49_MSTN_Myostatin_10032022.txt.gz")
OUT_DIR         <- file.path(RESULTS_DIR, "mr_reverse_alst_to_mstn")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

P_THRESH   <- 5e-8
P_FALLBACK <- 5e-6
CLUMP_R2   <- 0.001
CLUMP_KB   <- 10000

check_opengwas_jwt <- function() {
  if (!nzchar(Sys.getenv("OPENGWAS_JWT", ""))) {
    stop("OPENGWAS_JWT is not set. Register at https://api.opengwas.io/ and export ",
         "OPENGWAS_JWT before running.")
  }
}
check_opengwas_jwt()

cat("=== Reverse two-sample MR: ALST (UKB) → MSTN/GDF8 (deCODE Iceland) ===\n")
cat("Output:", OUT_DIR, "\n\n")

# ─── 1. Load ALST exposure GWAS (genome-wide significant) ───
cat("=== Reading ALST (exposure) GWAS — genome-wide significant SNPs ===\n")
s2_dir <- file.path(REGENIE_SCRATCH, "ALST", "full", "step2")
s2_files <- list.files(s2_dir, pattern = "_ALST\\.regenie(\\.gz)?$", full.names = TRUE)
cat("  ALST step2 files:", length(s2_files), "\n")

COL_NAMES <- c("CHROM","GENPOS","ID","ALLELE0","ALLELE1","A1FREQ","N",
               "TEST","BETA","SE","CHISQ","LOG10P","EXTRA")

log10p_thresh <- -log10(P_THRESH)

read_sig <- function(f) {
  cmd <- sprintf("awk 'NR==1 || $12+0 >= %.6f' '%s'", log10p_thresh, f)
  fread(cmd = cmd, header = TRUE)
}

alst_sig <- rbindlist(lapply(s2_files, read_sig), use.names = TRUE)
setnames(alst_sig, COL_NAMES)
alst_sig[, P := 10^(-LOG10P)]
cat("  ALST genome-wide significant SNPs (p <", P_THRESH, "):", format(nrow(alst_sig), big.mark = ","), "\n")

if (nrow(alst_sig) == 0) {
  cat("  Relaxing to p <", P_FALLBACK, "\n")
  log10p_thresh <- -log10(P_FALLBACK)
  alst_sig <- rbindlist(lapply(s2_files, read_sig), use.names = TRUE)
  setnames(alst_sig, COL_NAMES)
  alst_sig[, P := 10^(-LOG10P)]
  cat("  ALST suggestive SNPs:", format(nrow(alst_sig), big.mark = ","), "\n")
}

if (nrow(alst_sig) == 0) stop("No ALST instruments found at either threshold.")

# ─── 2. Format as exposure and clump ───
cat("\n=== Formatting ALST instruments ===\n")
alst_exp <- data.frame(
  SNP = alst_sig$ID,
  beta.exposure = alst_sig$BETA,
  se.exposure = alst_sig$SE,
  pval.exposure = alst_sig$P,
  effect_allele.exposure = alst_sig$ALLELE1,
  other_allele.exposure = alst_sig$ALLELE0,
  eaf.exposure = alst_sig$A1FREQ,
  exposure = "ALST_BMIadj",
  id.exposure = "ALST_BMIadj",
  samplesize.exposure = alst_sig$N,
  stringsAsFactors = FALSE
)
cat("  Pre-clump SNPs:", nrow(alst_exp), "\n")

# Distance-based pruning using CHROM/GENPOS from the GWAS (no API needed for
# 126K+ SNPs which would exceed the OpenGWAS payload limit).
cat("  Distance-based pruning (", CLUMP_KB, "kb windows, greedy by p-value)...\n")
prune_dt <- data.table(
  SNP = alst_sig$ID,
  chr = alst_sig$CHROM,
  pos = alst_sig$GENPOS,
  pval = alst_sig$P
)
setorder(prune_dt, pval)
keep <- rep(FALSE, nrow(prune_dt))
keep[1] <- TRUE
for (i in 2:nrow(prune_dt)) {
  kept_same_chr <- which(keep & prune_dt$chr == prune_dt$chr[i])
  if (length(kept_same_chr) == 0 ||
      all(abs(prune_dt$pos[i] - prune_dt$pos[kept_same_chr]) > CLUMP_KB * 1000)) {
    keep[i] <- TRUE
  }
}
pruned_snps <- prune_dt$SNP[keep]
alst_clumped <- alst_exp[alst_exp$SNP %in% pruned_snps, ]

cat("  ALST instruments after clumping:", nrow(alst_clumped), "\n")

if (nrow(alst_clumped) == 0) stop("No ALST instruments after clumping.")

# Report instrument strength
alst_clumped$F_stat <- (alst_clumped$beta.exposure / alst_clumped$se.exposure)^2
cat("  F-stat: min =", round(min(alst_clumped$F_stat), 1),
    ", median =", round(median(alst_clumped$F_stat), 1),
    ", max =", round(max(alst_clumped$F_stat), 1), "\n")
cat("  Instruments with F < 10:", sum(alst_clumped$F_stat < 10), "\n")

# ─── 3. Load deCODE MSTN outcome (instrument SNPs only) ───
cat("\n=== Reading deCODE MSTN/Myostatin outcome (by rsID) ===\n")
cat("  File:", DECODE_MSTN, "\n")

snp_tmp <- tempfile(fileext = ".txt")
writeLines(as.character(alst_clumped$SNP), snp_tmp)

cmd <- sprintf(
  "zcat '%s' | awk -F'\\t' 'FNR==NR{a[$1];next} FNR==1 || ($4 in a)' '%s' /dev/stdin",
  DECODE_MSTN, snp_tmp
)
mstn_raw <- fread(cmd = cmd, header = TRUE)
unlink(snp_tmp)

cat("  deCODE MSTN SNPs matching instruments:", nrow(mstn_raw), "of", nrow(alst_clumped), "\n")

if (nrow(mstn_raw) == 0) {
  cat("\nWARNING: No rsID overlap. Trying broader match...\n")
  mstn_all <- fread(cmd = paste0("zcat '", DECODE_MSTN, "'"), header = TRUE)
  shared <- intersect(alst_clumped$SNP, mstn_raw$rsids)
  cat("  Shared rsIDs:", length(shared), "\n")
  if (length(shared) == 0) stop("Zero rsID overlap between ALST instruments and deCODE MSTN.")
}

mstn_out <- data.frame(
  SNP = mstn_raw$rsids,
  beta.outcome = mstn_raw$Beta,
  se.outcome = mstn_raw$SE,
  pval.outcome = mstn_raw$Pval,
  effect_allele.outcome = mstn_raw$effectAllele,
  other_allele.outcome = mstn_raw$otherAllele,
  eaf.outcome = mstn_raw$ImpMAF,
  outcome = "MSTN_deCODE",
  id.outcome = "MSTN_deCODE",
  samplesize.outcome = mstn_raw$N,
  stringsAsFactors = FALSE
)

# ─── 4. Harmonise ───
cat("\n=== Harmonising exposure (ALST) and outcome (MSTN) ===\n")
har <- tryCatch(
  harmonise_data(alst_clumped, mstn_out, action = 2),
  error = function(e) { cat("Harmonise error:", e$message, "\n"); NULL }
)

if (is.null(har) || sum(har$mr_keep) == 0) {
  stop("Harmonisation failed or produced zero MR-keep SNPs.")
}
har <- har[har$mr_keep, ]
cat("  Harmonised & MR-keep SNPs:", nrow(har), "\n")

# ─── 5. Save instrument details ───
inst_info <- har[, c("SNP","beta.exposure","se.exposure","pval.exposure",
                       "beta.outcome","se.outcome","pval.outcome",
                       "effect_allele.exposure","other_allele.exposure","eaf.exposure")]
inst_info$F_stat <- (inst_info$beta.exposure / inst_info$se.exposure)^2
fwrite(inst_info, file.path(OUT_DIR, "mr_reverse_alst_to_mstn_instruments.csv"))
cat("  Saved instrument details\n")

# ─── 6. Run MR ───
cat("\n=== Running MR (ALST → MSTN/GDF8) ===\n")
res <- tryCatch(mr(har), error = function(e) {
  cat("MR error:", e$message, "\n"); NULL
})

if (is.null(res) || nrow(res) == 0) stop("MR produced no results.")

cat("\n  --- MR Results ---\n")
for (r in seq_len(nrow(res))) {
  cat(sprintf("  %-30s b=%8.4f se=%8.4f p=%.2e nsnp=%d\n",
              res$method[r], res$b[r], res$se[r], res$pval[r], res$nsnp[r]))
}

# Sensitivity analyses
het <- NULL; plt <- NULL; stg <- NULL
if (nrow(har) >= 2) {
  het <- tryCatch(mr_heterogeneity(har), error = function(e) NULL)
  plt <- tryCatch(mr_pleiotropy_test(har), error = function(e) NULL)

  if (!is.null(het)) {
    cat("\n  --- Heterogeneity ---\n")
    for (r in seq_len(nrow(het))) {
      cat(sprintf("  %-30s Q=%.2f Q_pval=%.2e\n",
                  het$method[r], het$Q[r], het$Q_pval[r]))
    }
  }

  if (!is.null(plt)) {
    cat("\n  --- MR-Egger Intercept (Pleiotropy) ---\n")
    cat(sprintf("  intercept=%.4f se=%.4f p=%.2e\n",
                plt$egger_intercept[1], plt$se[1], plt$pval[1]))
  }
}

stg <- tryCatch(directionality_test(har), error = function(e) NULL)
if (!is.null(stg)) {
  cat("\n  --- Steiger Directionality ---\n")
  cat(sprintf("  correct_direction=%s steiger_pval=%.2e\n",
              stg$correct_causal_direction[1], stg$steiger_pval[1]))
}

# ─── 7. Save all results ───
cat("\n=== Saving results ===\n")

fwrite(res, file.path(OUT_DIR, "mr_reverse_alst_to_mstn_all_methods.csv"))
cat("  All methods:", nrow(res), "rows\n")

if (!is.null(het)) {
  fwrite(het, file.path(OUT_DIR, "mr_reverse_alst_to_mstn_heterogeneity.csv"))
  cat("  Heterogeneity saved\n")
}
if (!is.null(plt)) {
  fwrite(as.data.table(plt), file.path(OUT_DIR, "mr_reverse_alst_to_mstn_pleiotropy.csv"))
  cat("  Pleiotropy saved\n")
}
if (!is.null(stg)) {
  fwrite(as.data.table(stg), file.path(OUT_DIR, "mr_reverse_alst_to_mstn_steiger.csv"))
  cat("  Steiger saved\n")
}

fwrite(as.data.table(har), file.path(OUT_DIR, "mr_reverse_alst_to_mstn_harmonised.csv"))
cat("  Harmonised data saved\n")

# IVW summary
ivw <- res[res$method == "Inverse variance weighted", ]
if (nrow(ivw) > 0) {
  fwrite(ivw, file.path(OUT_DIR, "mr_reverse_alst_to_mstn_IVW_summary.csv"))
  cat("\n  === IVW Summary ===\n")
  cat(sprintf("  b=%.4f se=%.4f p=%.2e nsnp=%d\n",
              ivw$b[1], ivw$se[1], ivw$pval[1], ivw$nsnp[1]))
} else {
  wald <- res[res$method == "Wald ratio", ]
  if (nrow(wald) > 0) {
    fwrite(wald, file.path(OUT_DIR, "mr_reverse_alst_to_mstn_Wald_summary.csv"))
    cat("\n  === Wald Ratio Summary ===\n")
    cat(sprintf("  b=%.4f se=%.4f p=%.2e nsnp=%d\n",
                wald$b[1], wald$se[1], wald$pval[1], wald$nsnp[1]))
  }
}

# ─── 8. Diagnostic plots ───
cat("\n=== Generating diagnostic plots ===\n")

tryCatch({
  if (nrow(har) >= 2) {
    p_scatter <- mr_scatter_plot(res, har)
    ggsave(file.path(OUT_DIR, "mr_reverse_alst_to_mstn_scatter.pdf"),
           p_scatter[[1]], width = 8, height = 6)
    cat("  Scatter plot saved\n")

    p_forest <- mr_forest_plot(mr_singlesnp(har))
    ggsave(file.path(OUT_DIR, "mr_reverse_alst_to_mstn_forest.pdf"),
           p_forest[[1]], width = 8, height = max(6, nrow(har) * 0.3 + 2))
    cat("  Forest plot saved\n")

    p_funnel <- mr_funnel_plot(mr_singlesnp(har))
    ggsave(file.path(OUT_DIR, "mr_reverse_alst_to_mstn_funnel.pdf"),
           p_funnel[[1]], width = 8, height = 6)
    cat("  Funnel plot saved\n")

    p_loo <- mr_leaveoneout_plot(mr_leaveoneout(har))
    ggsave(file.path(OUT_DIR, "mr_reverse_alst_to_mstn_leaveoneout.pdf"),
           p_loo[[1]], width = 8, height = max(6, nrow(har) * 0.3 + 2))
    cat("  Leave-one-out plot saved\n")
  } else {
    cat("  Single instrument — skipping multi-SNP diagnostic plots\n")
  }
}, error = function(e) cat("  Plot error:", e$message, "\n"))

cat("\n=== Done: reverse MR ALST → MSTN/GDF8 ===\n")
cat("Results:", OUT_DIR, "\n")
cat("Design: TRUE two-sample (UKB ALST instruments, deCODE Iceland MSTN outcome)\n")
