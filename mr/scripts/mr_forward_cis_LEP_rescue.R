#!/usr/bin/env Rscript
# LEP forward cis MR rescue: palindromic SNP (rs10487505) dropped by action=2.
# Three analyses:
#   A) UKB pQTL, action=1 (keep palindromic — same build justification)
#   B) UKB pQTL, action=3 (drop ALL palindromic — strictest sensitivity)
#   C) deCODE SomaScan pQTL as external instrument source (sensitivity)


# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

SCRIPT_DIR <- Sys.getenv(
  "MR_ALST_SCRIPT_DIR",
  file.path(ALST_REPO, "mr/scripts")
)
source(file.path(SCRIPT_DIR, "mr_alst_shared.R"))
check_opengwas_jwt()

OUT_DIR <- file.path(OUT_BASE, "forward_cis", "LEP_rescue")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

cat("=== LEP forward cis MR rescue ===\n")
cat("Output:", OUT_DIR, "\n\n")

LEP_TSS   <- 127881331L
LEP_CHR   <- 7L
LEP_GENE  <- "LEP"
LEP_EXP   <- "protein_x.1572"

DECODE_FILE <- Sys.getenv(
  "DECODE_LEP_FILE",
  file.path(DECODE_DIR, "Proteomics_SMP_PC0_8484_24_LEP_Leptin_10032022.txt.gz")
)

# ---- Read ALST outcome (chr7 only — all we need for cis) ----
cat("Reading ALST outcome (chr7 only)...\n")
alst <- read_regenie("ALST", chr = LEP_CHR)
cat("  ALST chr7 SNPs:", format(nrow(alst), big.mark = ","), "\n\n")

# ---- Helper: run MR for a given exposure df + action, save results ----
run_lep_mr <- function(exp_clumped, alst_dt, label, action_val) {
  cat("\n--- ", label, " (action=", action_val, ") ---\n", sep = "")
  if (is.null(exp_clumped) || nrow(exp_clumped) == 0) {
    cat("  No instruments — skipping.\n")
    return(NULL)
  }
  cat("  Instruments:", nrow(exp_clumped), "\n")

  out_match <- alst_dt[ID %in% exp_clumped$SNP]
  cat("  Outcome matches:", nrow(out_match), "\n")
  if (nrow(out_match) == 0) { cat("  No outcome matches.\n"); return(NULL) }

  out_dat <- format_out(out_match, "ALST_BMIadj", "ALST_BMIadj")
  har <- tryCatch(
    harmonise_data(exp_clumped, out_dat, action = action_val),
    error = function(e) { cat("  Harmonize error:", e$message, "\n"); NULL })
  if (is.null(har) || sum(har$mr_keep) == 0) {
    cat("  No SNPs kept after harmonization.\n")
    return(NULL)
  }
  cat("  Harmonized (mr_keep):", sum(har$mr_keep), "\n")
  s <- run_mr_suite(har, LEP_GENE, "cis", "forward")
  if (!is.null(s$mr) && nrow(s$mr)) {
    s$mr$analysis <- label
    s$mr$harmonise_action <- action_val
    for (r in seq_len(nrow(s$mr)))
      cat(sprintf("    %-25s b=%8.4f se=%8.4f p=%.2e nsnp=%d\n",
                  s$mr$method[r], s$mr$b[r], s$mr$se[r], s$mr$pval[r], s$mr$nsnp[r]))
  }
  if (!is.null(s$inst)) { s$inst$analysis <- label; s$inst$harmonise_action <- action_val }
  if (!is.null(s$het))  { s$het$analysis  <- label; s$het$harmonise_action  <- action_val }
  if (!is.null(s$plt))  { s$plt$analysis  <- label; s$plt$harmonise_action  <- action_val }
  if (!is.null(s$steiger)) { s$steiger$analysis <- label; s$steiger$harmonise_action <- action_val }
  s
}

# ===========================================================================
# A) UKB pQTL, action=1
# ===========================================================================
cat("=== A: UKB pQTL, action=1 (keep palindromic) ===\n")
exp_ss <- read_regenie(LEP_EXP, chr = LEP_CHR)
exp_cis <- exp_ss[CHROM == LEP_CHR &
                    GENPOS >= (LEP_TSS - CIS_WINDOW) &
                    GENPOS <= (LEP_TSS + CIS_WINDOW)]
exp_sig <- exp_cis[P < P_THRESH]
if (nrow(exp_sig) == 0) { exp_sig <- exp_cis[P < P_FALLBACK] }
cat("  UKB LEP cis significant:", nrow(exp_sig), "\n")

ukb_dat <- format_exp(exp_sig, LEP_GENE, LEP_EXP, add_chr = TRUE)
ukb_clumped <- openid_clump(ukb_dat, "LEP_cis_ukb")
cat("  After clump:", nrow(ukb_clumped), "\n")

res_a <- run_lep_mr(ukb_clumped, alst, "UKB_action1", action_val = 1)

# ===========================================================================
# B) UKB pQTL, action=3
# ===========================================================================
cat("\n=== B: UKB pQTL, action=3 (exclude all palindromic) ===\n")
res_b <- run_lep_mr(ukb_clumped, alst, "UKB_action3", action_val = 3)

rm(exp_ss, exp_cis, exp_sig, ukb_dat); invisible(gc())

# ===========================================================================
# C) deCODE external pQTL
# ===========================================================================
cat("\n=== C: deCODE SomaScan pQTL (external instruments) ===\n")
if (!file.exists(DECODE_FILE)) {
  cat("  deCODE file not found:", DECODE_FILE, "\n")
  res_c <- NULL
} else {
  decode <- data.table::fread(DECODE_FILE)
  decode_chr <- sub("^chr", "", decode$Chrom)
  decode_cis <- decode[decode_chr == as.character(LEP_CHR) &
                         Pos >= (LEP_TSS - CIS_WINDOW) &
                         Pos <= (LEP_TSS + CIS_WINDOW)]
  decode_sig <- decode_cis[Pval < P_THRESH]
  if (nrow(decode_sig) == 0) decode_sig <- decode_cis[Pval < P_FALLBACK]
  cat("  deCODE LEP cis significant:", nrow(decode_sig), "\n")

  # Use rsids column; drop rows without valid rs IDs
  decode_sig <- decode_sig[grepl("^rs[0-9]", rsids)]
  cat("  With valid rsID:", nrow(decode_sig), "\n")

  if (nrow(decode_sig) > 0) {
    decode_exp <- data.frame(
      SNP = decode_sig$rsids,
      beta.exposure = decode_sig$Beta,
      se.exposure = decode_sig$SE,
      pval.exposure = decode_sig$Pval,
      effect_allele.exposure = decode_sig$effectAllele,
      other_allele.exposure = decode_sig$otherAllele,
      eaf.exposure = decode_sig$ImpMAF,
      exposure = "LEP_deCODE",
      id.exposure = "LEP_deCODE",
      samplesize.exposure = decode_sig$N,
      stringsAsFactors = FALSE
    )

    decode_clumped <- openid_clump(decode_exp, "LEP_cis_decode")
    cat("  After clump:", nrow(decode_clumped), "\n")

    # action=2 is fine for cross-study (deCODE vs UKB); action=1 as sensitivity
    res_c  <- run_lep_mr(decode_clumped, alst, "deCODE_action2", action_val = 2)
    res_c1 <- run_lep_mr(decode_clumped, alst, "deCODE_action1", action_val = 1)
  } else {
    cat("  No valid deCODE instruments.\n")
    res_c <- NULL; res_c1 <- NULL
  }
}

# ===========================================================================
# Save all results
# ===========================================================================
cat("\n=== Saving LEP rescue results ===\n")
all_results <- list(res_a, res_b, res_c, res_c1)
all_results <- all_results[!sapply(all_results, is.null)]

collect <- function(field) {
  lst <- lapply(all_results, function(x) x[[field]])
  lst <- lst[!sapply(lst, is.null)]
  if (length(lst)) data.table::rbindlist(lst, fill = TRUE) else NULL
}

for (info in list(
  list("mr",      "LEP_rescue_all_methods.csv"),
  list("het",     "LEP_rescue_heterogeneity.csv"),
  list("plt",     "LEP_rescue_pleiotropy.csv"),
  list("steiger", "LEP_rescue_steiger.csv"),
  list("inst",    "LEP_rescue_instruments.csv")
)) {
  dt <- collect(info[[1]])
  fp <- file.path(OUT_DIR, info[[2]])
  if (!is.null(dt) && nrow(dt) > 0) {
    data.table::fwrite(dt, fp)
    cat("  ", info[[2]], " (", nrow(dt), " rows)\n", sep = "")
  } else {
    cat("  ", info[[2]], ": empty\n", sep = "")
  }
}

cat("\n=== Done LEP rescue ===\n")
cat("Results:", OUT_DIR, "\n")
