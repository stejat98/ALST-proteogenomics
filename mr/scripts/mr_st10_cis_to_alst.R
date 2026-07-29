#!/usr/bin/env Rscript
# Proteome-wide cis-MR: UKB-PPP ST10 cis-pQTL instruments → BMI-adjusted ALST GWAS.
#
# Exposure: UKB-PPP published cis-pQTLs (Sun et al. Nature 2023, ST10; NOT BMI-adjusted).
# Outcome:  In-house BMI-adjusted ALST REGENIE GWAS (hallmarks held-out sample).
#
# Design: mostly single-instrument Wald ratio (ST10 has ~1 cis locus per protein);
#         proteins with 2 cis loci get IVW + sensitivity methods.
#
# Validation: for the 7 proteins with in-house BMI-adj pQTL, compare ST10 vs in-house MR.



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(TwoSampleMR)
})

ALST_PWAS_CSV   <- file.path(RESULTS_DIR, "ALST_PWAS_all_proteins_adj_BMI_GlycStatus.csv")
OUT_DIR         <- file.path(RESULTS_DIR, "mr_st10_cis_to_alst")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

RESTRICT_TO_BONF <- Sys.getenv("MR_RESTRICT_BONF", "1") == "1"

cat("=== Proteome-wide cis-MR: UKB-PPP ST10 → ALST (BMI-adj) ===\n")
cat("Restrict to ALST Bonferroni proteins:", RESTRICT_TO_BONF, "\n")
cat("Output:", OUT_DIR, "\n\n")

# --- Load ST10 cis instruments ---
cat("Loading ST10 cis-pQTLs...\n")
st10 <- as.data.table(read_excel(ST10_FILE, sheet = "ST10", skip = 3))
setnames(st10, c("Variant ID (CHROM:GENPOS (hg37):A0:A1:imp:v1)"), c("VariantID"))
cis <- st10[`cis/trans` == "cis" & rsID != "-" & !is.na(rsID)]
cat("  Cis pQTLs with rsID:", nrow(cis), "\n")
cat("  Unique proteins:", uniqueN(cis[["Assay Target"]]), "\n")

# Parse alleles from VariantID (CHROM:GENPOS:A0:A1:imp:v1)
cis[, c("vid_chr", "vid_pos", "vid_a0", "vid_a1") := tstrsplit(VariantID, ":", keep = 1:4)]

# --- Load ALST PWAS to get protein list + gene mapping ---
coding143 <- fread(CODING143, sep = "\t", quote = "")
coding143[, gene := sub(";.*", "", meaning)]
coding143[, olink_idx := as.character(coding)]

alst_pwas <- fread(ALST_PWAS_CSV)
alst_prot <- alst_pwas[grepl("scale\\(protein_x", term)]
alst_prot[, olink_idx := sub("^protein_x\\.", "", Exposure)]
alst_prot <- merge(alst_prot, coding143[, .(olink_idx, gene)], by = "olink_idx", all.x = TRUE)
alst_prot[is.na(gene) | gene == "", code := paste0("idx.", olink_idx)]
alst_prot[!is.na(gene) & gene != "", code := gene]
alst_prot[, Bonf := p.adjust(p.value, method = "bonferroni")]
alst_prot[, FDR := p.adjust(p.value, method = "BH")]

if (RESTRICT_TO_BONF) {
  target_genes <- alst_prot[Bonf < 0.05, unique(code)]
  cat("Restricting to ALST Bonferroni proteins:", length(target_genes), "\n")
} else {
  target_genes <- unique(alst_prot$code)
  cat("Using all ALST PWAS proteins:", length(target_genes), "\n")
}

# Intersect with ST10 cis availability
cis_genes <- unique(cis[["Assay Target"]])
run_genes <- intersect(target_genes, cis_genes)
cat("Proteins with ST10 cis instruments:", length(run_genes), "\n\n")

# --- Read ALST outcome GWAS (all chromosomes, only instrument SNPs) ---
cat("Reading ALST outcome GWAS (instrument SNPs only)...\n")
all_rsids <- unique(cis[`Assay Target` %in% run_genes, rsID])
cat("  Unique instrument rsIDs to look up:", length(all_rsids), "\n")

s2_dir <- file.path(REGENIE_SCRATCH, "ALST", "full", "step2")
s2_files <- list.files(s2_dir, pattern = "_ALST\\.regenie(\\.gz)?$", full.names = TRUE)
cat("  ALST step2 files:", length(s2_files), "\n")

snp_tmp <- tempfile(fileext = ".txt")
writeLines(all_rsids, snp_tmp)

read_alst_snps <- function(f) {
  cmd <- sprintf("awk 'FNR==NR{a[$1];next} FNR==1 || ($3 in a)' '%s' '%s'", snp_tmp, f)
  fread(cmd = cmd, header = TRUE)
}

alst_out <- rbindlist(lapply(s2_files, read_alst_snps), use.names = TRUE)
unlink(snp_tmp)

COL_NAMES <- c("CHROM","GENPOS","ID","ALLELE0","ALLELE1","A1FREQ","N","TEST","BETA","SE","CHISQ","LOG10P","EXTRA")
setnames(alst_out, COL_NAMES)
alst_out[, P := 10^(-LOG10P)]
cat("  ALST outcome SNPs loaded:", nrow(alst_out), "\n")
cat("  Unique rsIDs found:", uniqueN(alst_out$ID), "of", length(all_rsids), "requested\n\n")

# --- Run MR per protein ---
cat("Running MR for", length(run_genes), "proteins...\n")
cat(strrep("=", 70), "\n")

MR_ALL   <- list()
INST_ALL <- list()
t0 <- proc.time()[3]

for (i in seq_along(run_genes)) {
  g <- run_genes[i]

  inst <- cis[`Assay Target` == g]

  exp_dat <- data.frame(
    SNP = inst$rsID,
    beta.exposure = as.numeric(inst$BETA),
    se.exposure = as.numeric(inst$SE),
    pval.exposure = 10^(-as.numeric(inst[["log10(p)"]])),
    effect_allele.exposure = inst$vid_a1,
    other_allele.exposure = inst$vid_a0,
    eaf.exposure = as.numeric(inst$A1FREQ),
    exposure = g,
    id.exposure = g,
    stringsAsFactors = FALSE
  )

  out_match <- alst_out[ID %in% inst$rsID]
  if (nrow(out_match) == 0) next

  out_dat <- data.frame(
    SNP = out_match$ID,
    beta.outcome = out_match$BETA,
    se.outcome = out_match$SE,
    pval.outcome = out_match$P,
    effect_allele.outcome = out_match$ALLELE1,
    other_allele.outcome = out_match$ALLELE0,
    eaf.outcome = out_match$A1FREQ,
    outcome = "ALST_BMIadj",
    id.outcome = "ALST_BMIadj",
    samplesize.outcome = out_match$N,
    stringsAsFactors = FALSE
  )

  har <- tryCatch(
    harmonise_data(exp_dat, out_dat, action = 2),
    error = function(e) NULL
  )
  if (is.null(har) || sum(har$mr_keep) == 0) next

  har <- har[har$mr_keep, ]

  # Instrument-level info
  inst_info <- har[, c("SNP","beta.exposure","se.exposure","pval.exposure",
                        "beta.outcome","se.outcome","pval.outcome",
                        "effect_allele.exposure","other_allele.exposure","eaf.exposure")]
  inst_info$gene <- g
  inst_info$F_stat <- (inst_info$beta.exposure / inst_info$se.exposure)^2
  INST_ALL[[length(INST_ALL) + 1]] <- inst_info

  res <- tryCatch(mr(har), error = function(e) NULL)
  if (is.null(res) || nrow(res) == 0) next

  res$gene <- g

  # Add sensitivity for multi-SNP
  if (nrow(har) >= 2) {
    het <- tryCatch(mr_heterogeneity(har), error = function(e) NULL)
    plt <- tryCatch(mr_pleiotropy_test(har), error = function(e) NULL)
    if (!is.null(het)) res$Q <- het$Q[1]
    if (!is.null(het)) res$Q_pval <- het$Q_pval[1]
    if (!is.null(plt)) res$egger_intercept_pval <- plt$pval[1]
  }

  # Steiger
  stg <- tryCatch(directionality_test(har), error = function(e) NULL)
  if (!is.null(stg)) {
    res$steiger_correct_direction <- stg$correct_causal_direction[1]
    res$steiger_pval <- stg$steiger_pval[1]
  }

  # ALST PWAS info for this gene
  pwas_row <- alst_prot[code == g]
  if (nrow(pwas_row) > 0) {
    res$alst_pwas_beta <- pwas_row$estimate[1]
    res$alst_pwas_pval <- pwas_row$p.value[1]
    res$alst_pwas_bonf <- pwas_row$Bonf[1]
    res$alst_pwas_fdr <- pwas_row$FDR[1]
  }

  MR_ALL[[length(MR_ALL) + 1]] <- res

  if (i %% 200 == 0) {
    elapsed <- proc.time()[3] - t0
    cat(sprintf("  [%d/%d] %s  elapsed=%.0fs\n", i, length(run_genes), g, elapsed))
  }
}

cat(strrep("=", 70), "\n")

# --- Save results ---
if (length(MR_ALL) > 0) {
  mr_dt <- rbindlist(MR_ALL, fill = TRUE)
  inst_dt <- rbindlist(INST_ALL, fill = TRUE)

  mr_dt[, mr_fdr := p.adjust(pval, method = "BH"), by = method]
  mr_dt[, mr_bonf := p.adjust(pval, method = "bonferroni"), by = method]

  fwrite(mr_dt, file.path(OUT_DIR, "mr_st10_cis_alst_all_methods.csv"))
  fwrite(inst_dt, file.path(OUT_DIR, "mr_st10_cis_alst_instruments.csv"))

  wald <- mr_dt[method == "Wald ratio"]
  ivw <- mr_dt[method == "Inverse variance weighted"]
  primary <- rbind(wald, ivw)
  fwrite(primary, file.path(OUT_DIR, "mr_st10_cis_alst_primary.csv"))

  cat("\nResults:\n")
  cat("  Proteins with MR results:", uniqueN(mr_dt$gene), "\n")
  cat("  Wald ratio results:", nrow(wald), "\n")
  cat("  IVW results:", nrow(ivw), "\n")
  cat("  Primary (Wald + IVW) nominal P < 0.05:", sum(primary$pval < 0.05), "\n")
  cat("  Primary FDR < 0.05:", sum(primary$mr_fdr < 0.05, na.rm = TRUE), "\n")
  cat("  Primary Bonferroni < 0.05:", sum(primary$mr_bonf < 0.05, na.rm = TRUE), "\n")

  cat("\n  Mean F-stat:", round(mean(inst_dt$F_stat, na.rm = TRUE), 1), "\n")
  cat("  Median F-stat:", round(median(inst_dt$F_stat, na.rm = TRUE), 1), "\n")
  cat("  F < 10:", sum(inst_dt$F_stat < 10, na.rm = TRUE), "/", nrow(inst_dt), "\n")

  if (any(!is.na(mr_dt$steiger_correct_direction))) {
    cat("  Steiger correct direction:",
        sum(mr_dt$steiger_correct_direction == TRUE, na.rm = TRUE), "/",
        sum(!is.na(mr_dt$steiger_correct_direction)), "\n")
  }
} else {
  cat("\nNo MR results produced.\n")
}

cat("\nOutput dir:", OUT_DIR, "\n")
elapsed_total <- proc.time()[3] - t0
cat(sprintf("Total time: %.1f min\n", elapsed_total / 60))
cat("=== Done ===\n")
