#!/usr/bin/env Rscript
# Reverse two-sample MR: ALST (UKB held-out instruments) -> ITIH3 / HYAL1 (deCODE).
# Reuses the exact 151 clumped ALST_BMIadj instruments already built for the MSTN
# reverse run (same exposure), looked up in each deCODE SomaScan protein file.
# Purpose: test whether ITIH3/HYAL1 are muscle-mass *secretion biomarkers*
# (i.e. does genetically-higher lean mass change the protein?). A null = the
# forward causal signal is NOT reverse-causation contamination (unlike a biomarker).


# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({ library(data.table); library(TwoSampleMR) })

INSTR      <- file.path(RESULTS_DIR, "mr_reverse_alst_to_mstn/mr_reverse_alst_to_mstn_instruments.csv")
OUT_CSV    <- file.path(RESULTS_DIR, "mr_reverse_alst_to_targets_decode.csv")

FILES <- list(
  ITIH3 = file.path(DECODE_DIR, "Proteomics_SMP_PC0_7145_1_ITIH3_ITIH3_10032022.txt.gz"),
  HYAL1 = file.path(DECODE_DIR, "Proteomics_SMP_PC0_8309_12_HYAL1_HYAL1_10032022.txt.gz")
)

# --- ALST exposure instruments (already clumped, GW-sig) ---
ins <- fread(INSTR)
exp_dat <- data.frame(
  SNP = ins$SNP,
  beta.exposure = ins$beta.exposure, se.exposure = ins$se.exposure,
  pval.exposure = ins$pval.exposure,
  effect_allele.exposure = ins$effect_allele.exposure,
  other_allele.exposure  = ins$other_allele.exposure,
  eaf.exposure = ins$eaf.exposure,
  exposure = "ALST_BMIadj", id.exposure = "ALST_BMIadj",
  stringsAsFactors = FALSE
)
cat("ALST instruments:", nrow(exp_dat), "\n")

all_res <- list()
for (g in names(FILES)) {
  cat("\n=== Reverse MR: ALST ->", g, "(deCODE) ===\n")
  # deCODE cols: Chrom Pos Name rsids effectAllele otherAllele Beta Pval minus_log10_pval SE N ImpMAF
  full <- fread(cmd = paste0("zcat '", FILES[[g]], "'"), header = TRUE)
  raw <- full[rsids %in% exp_dat$SNP]
  rm(full); invisible(gc())
  cat("  deCODE", g, "SNPs matching instruments:", nrow(raw), "\n")
  if (nrow(raw) == 0) next

  out_dat <- data.frame(
    SNP = raw$rsids, beta.outcome = raw$Beta, se.outcome = raw$SE,
    pval.outcome = raw$Pval,
    effect_allele.outcome = raw$effectAllele, other_allele.outcome = raw$otherAllele,
    eaf.outcome = raw$ImpMAF,
    outcome = paste0(g, "_deCODE"), id.outcome = paste0(g, "_deCODE"),
    samplesize.outcome = raw$N, stringsAsFactors = FALSE
  )

  har <- harmonise_data(exp_dat, out_dat, action = 2)
  har <- har[har$mr_keep, ]
  cat("  Harmonised SNPs:", nrow(har), "\n")
  res <- mr(har)
  res$gene <- g
  print(res[, c("method","nsnp","b","se","pval")])
  all_res[[g]] <- as.data.table(res)
}

out <- rbindlist(all_res, fill = TRUE)
fwrite(out, OUT_CSV)
cat("\nWrote:", OUT_CSV, "\n")
