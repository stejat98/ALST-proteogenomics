#!/usr/bin/env Rscript
# Master evidence table: PWAS + ST10 cis-MR + deCODE cis-MR for ALST.
# Merges all three evidence streams into a single protein-level table.



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(data.table)
})

RESULTS   <- RESULTS_DIR
OUT_FILE  <- file.path(RESULTS, "ALST_master_evidence_table.csv")

cat("=== Building ALST master evidence table ===\n\n")

# ─── 1) Gene name mapping ───
coding143 <- fread(CODING143, sep = "\t", quote = "")
coding143[, gene := sub(";.*", "", meaning)]
coding143[, olink_idx := as.character(coding)]

# ─── 2) PWAS (observational, BMI + GlycemicStatus adjusted) ───
cat("Loading PWAS...\n")
alst_pwas <- fread(file.path(RESULTS, "ALST_PWAS_all_proteins_adj_BMI_GlycStatus.csv"))
alst_prot <- alst_pwas[grepl("scale\\(protein_x", term)]
alst_prot[, olink_idx := sub("^protein_x\\.", "", Exposure)]
alst_prot <- merge(alst_prot, coding143[, .(olink_idx, gene)], by = "olink_idx", all.x = TRUE)
alst_prot[is.na(gene) | gene == "", gene := paste0("idx.", olink_idx)]

pwas <- alst_prot[, .(
  gene,
  olink_idx,
  pwas_beta     = estimate,
  pwas_se       = std.error,
  pwas_pval     = p.value,
  pwas_n        = SampleSize
)]
pwas[, pwas_fdr  := p.adjust(pwas_pval, method = "BH")]
pwas[, pwas_bonf := p.adjust(pwas_pval, method = "bonferroni")]
cat("  PWAS proteins:", nrow(pwas), "\n")
cat("  PWAS FDR<0.05:", sum(pwas$pwas_fdr < 0.05), "\n")
cat("  PWAS Bonf<0.05:", sum(pwas$pwas_bonf < 0.05), "\n\n")

# ─── 3) ST10 cis-MR (UKB-PPP, causal) ───
cat("Loading ST10 MR...\n")
st10 <- fread(file.path(RESULTS, "mr_st10_cis_to_alst/mr_st10_cis_alst_primary.csv"))
st10_slim <- st10[, .(
  gene         = gene,
  st10_method  = method,
  st10_nsnp    = nsnp,
  st10_beta    = b,
  st10_se      = se,
  st10_pval    = pval,
  st10_fdr     = mr_fdr,
  st10_bonf    = mr_bonf
)]
cat("  ST10 proteins:", nrow(st10_slim), "\n")
cat("  ST10 FDR<0.05:", sum(st10_slim$st10_fdr < 0.05), "\n")
cat("  ST10 Bonf<0.05:", sum(st10_slim$st10_bonf < 0.05), "\n\n")

# ─── 4) deCODE cis-MR (Iceland SomaScan, causal, external) ───
cat("Loading deCODE MR (merging chunks)...\n")
decode_dir <- file.path(RESULTS, "mr_decode_cis_to_alst")
decode_files <- list.files(decode_dir, pattern = "^mr_decode_cis_alst_primary_chunk.*\\.csv$",
                           full.names = TRUE)
decode_raw <- rbindlist(lapply(decode_files, fread), use.names = TRUE, fill = TRUE)

decode_slim <- decode_raw[, .(
  gene          = gene,
  decode_method = method,
  decode_nsnp   = nsnp,
  decode_beta   = b,
  decode_se     = se,
  decode_pval   = pval,
  decode_Q      = Q,
  decode_Q_pval = Q_pval,
  decode_egger_intercept_pval = egger_intercept_pval,
  decode_steiger_correct = steiger_correct_direction,
  decode_steiger_pval    = steiger_pval,
  decode_fdr   = mr_fdr,
  decode_bonf  = mr_bonf
)]
cat("  deCODE proteins:", nrow(decode_slim), "\n")
cat("  deCODE FDR<0.05:", sum(decode_slim$decode_fdr < 0.05), "\n")
cat("  deCODE Bonf<0.05:", sum(decode_slim$decode_bonf < 0.05), "\n\n")

# ─── 5) STEP 1 trial (semaglutide, BMI phenotype, non-T2D subgroup) ───
cat("Loading STEP 1 trial data...\n")
step1_raw <- fread(STEP1_CSV)
step1 <- step1_raw[Phenotype == "BMI" & Subgroup == "non T2D" & !is.na(effect_size),
  .(gene = code, step1_beta = effect_size, step1_se = std_error,
    step1_pval = pvalue)]
step1 <- step1[!duplicated(gene)]
cat("  STEP 1 proteins:", nrow(step1), "\n")
cat("  STEP 1 nominal P<0.05:", sum(step1$step1_pval < 0.05, na.rm = TRUE), "\n\n")

# ─── 6) STEP 2 trial (semaglutide, BMI phenotype, non-T2D subgroup) ───
cat("Loading STEP 2 trial data...\n")
step2_raw <- fread(STEP2_CSV)
step2 <- step2_raw[Phenotype == "BMI" & Subgroup == "non T2D" & !is.na(effect_size),
  .(gene = code, step2_beta = effect_size, step2_se = std_error,
    step2_pval = pvalue)]
step2 <- step2[!duplicated(gene)]
cat("  STEP 2 proteins:", nrow(step2), "\n")
cat("  STEP 2 nominal P<0.05:", sum(step2$step2_pval < 0.05, na.rm = TRUE), "\n\n")

# ─── 7) Merge all five streams on gene name ───
cat("Merging...\n")
master <- merge(pwas, st10_slim, by = "gene", all = TRUE)
master <- merge(master, decode_slim, by = "gene", all = TRUE)
master <- merge(master, step1, by = "gene", all.x = TRUE)
master <- merge(master, step2, by = "gene", all.x = TRUE)

# ─── 8) Derived columns ───
master[, pwas_dir   := fifelse(pwas_beta > 0, "+", "-")]
master[, st10_dir   := fifelse(st10_beta > 0, "+", "-")]
master[, decode_dir := fifelse(decode_beta > 0, "+", "-")]
master[, step1_dir  := fifelse(step1_beta > 0, "+", "-")]
master[, step2_dir  := fifelse(step2_beta > 0, "+", "-")]

master[, pwas_sig   := pwas_bonf < 0.05]
master[, st10_sig   := st10_fdr < 0.05]
master[, decode_sig := decode_fdr < 0.05]
master[, step1_sig  := !is.na(step1_pval) & step1_pval < 0.05]
master[, step2_sig  := !is.na(step2_pval) & step2_pval < 0.05]

master[, mr_concordant := !is.na(st10_dir) & !is.na(decode_dir) & st10_dir == decode_dir]
master[, triple_concordant := mr_concordant & !is.na(pwas_dir) & pwas_dir == st10_dir]

# STEP concordance: trial protein change should be OPPOSITE to PWAS direction
# (semaglutide lowers BMI → if protein is associated with lower ALST,
#  semaglutide should raise it if the association is causal/beneficial)
# We define STEP-concordant as: protein changed nominally (P<0.05) in trial
# AND direction is consistent with the triangulation framework.
# Here we use same-direction check for simplicity: STEP effect direction matches
# the observational/MR direction for the protein.
# NOTE: The interpretation depends on the framing — see below.

# For the evidence table, we track: does the STEP trial show the protein
# significantly changed (P<0.05), and is that change in the same direction as
# the PWAS/MR effect?  If protein has negative PWAS beta (higher protein →
# lower ALST) and semaglutide increases the protein (positive trial beta),
# that's discordant (semaglutide would worsen lean mass via this protein).
# Concordant = trial moves protein in the direction that would INCREASE ALST.
# i.e. step_dir should be OPPOSITE to pwas_dir (if pwas says protein hurts
# lean mass, trial should lower that protein).
master[, step1_concordant := !is.na(step1_dir) & !is.na(pwas_dir) &
                             step1_sig & step1_dir != pwas_dir]
master[, step2_concordant := !is.na(step2_dir) & !is.na(pwas_dir) &
                             step2_sig & step2_dir != pwas_dir]
master[, any_step_concordant := step1_concordant | step2_concordant]

master[, quad_concordant := triple_concordant &
                            !is.na(pwas_sig) & pwas_sig &
                            !is.na(st10_sig) & st10_sig &
                            !is.na(decode_sig) & decode_sig &
                            any_step_concordant]

master[, n_evidence_streams := (fifelse(!is.na(pwas_sig) & pwas_sig, 1L, 0L) +
                                 fifelse(!is.na(st10_sig) & st10_sig, 1L, 0L) +
                                 fifelse(!is.na(decode_sig) & decode_sig, 1L, 0L) +
                                 fifelse(step1_concordant, 1L, 0L) +
                                 fifelse(step2_concordant, 1L, 0L))]

# ─── 9) Sort: most evidence first, then by PWAS p-value ───
setorder(master, -n_evidence_streams, pwas_pval, na.last = TRUE)

# ─── 10) Summary statistics ───
cat("\n=== Master table summary ===\n")
cat("Total unique proteins:", nrow(master), "\n")
cat("In PWAS:", sum(!is.na(master$pwas_pval)), "\n")
cat("In ST10 MR:", sum(!is.na(master$st10_pval)), "\n")
cat("In deCODE MR:", sum(!is.na(master$decode_pval)), "\n")
cat("In STEP 1:", sum(!is.na(master$step1_pval)), "\n")
cat("In STEP 2:", sum(!is.na(master$step2_pval)), "\n\n")

cat("Proteins significant in:\n")
cat("  5/5 streams:", sum(master$n_evidence_streams == 5, na.rm = TRUE), "\n")
cat("  4/5 streams:", sum(master$n_evidence_streams == 4, na.rm = TRUE), "\n")
cat("  3/5 streams:", sum(master$n_evidence_streams == 3, na.rm = TRUE), "\n")
cat("  2/5 streams:", sum(master$n_evidence_streams == 2, na.rm = TRUE), "\n")
cat("  1/5 streams:", sum(master$n_evidence_streams == 1, na.rm = TRUE), "\n")
cat("  0/5 streams:", sum(master$n_evidence_streams == 0, na.rm = TRUE), "\n\n")

cat("MR direction concordant (ST10 = deCODE):",
    sum(master$mr_concordant, na.rm = TRUE), "/",
    sum(!is.na(master$st10_dir) & !is.na(master$decode_dir)), "\n")
cat("Triple concordant (PWAS = ST10 = deCODE, same dir):",
    sum(master$triple_concordant, na.rm = TRUE), "\n")
cat("STEP 1 concordant (sig + opposite to PWAS dir):",
    sum(master$step1_concordant, na.rm = TRUE), "\n")
cat("STEP 2 concordant (sig + opposite to PWAS dir):",
    sum(master$step2_concordant, na.rm = TRUE), "\n")
cat("Any STEP concordant:", sum(master$any_step_concordant, na.rm = TRUE), "\n")
cat("Quadruple concordant (triple + any STEP):",
    sum(master$quad_concordant, na.rm = TRUE), "\n\n")

# Print the quadruple-concordant proteins
if (sum(master$quad_concordant, na.rm = TRUE) > 0) {
  cat("=== Quadruple concordant proteins ===\n")
  qc <- master[quad_concordant == TRUE,
    .(gene, pwas_beta, pwas_dir, st10_beta, decode_beta,
      step1_beta, step1_pval, step1_dir, step1_concordant,
      step2_beta, step2_pval, step2_dir, step2_concordant)]
  print(qc, nrows = 100)
  cat("\n")
}

# Also print triple concordant with STEP info for context
cat("=== Triple concordant proteins with STEP trial data ===\n")
tc <- master[triple_concordant == TRUE,
  .(gene, pwas_dir, st10_beta, decode_beta,
    step1_beta, step1_pval, step1_dir, step1_concordant,
    step2_beta, step2_pval, step2_dir, step2_concordant,
    quad_concordant)]
print(tc, nrows = 100)

# ─── 11) Write ───
fwrite(master, OUT_FILE)
cat("\nWrote:", OUT_FILE, "\n")
cat("  Rows:", nrow(master), " Columns:", ncol(master), "\n")

OUT_QUAD <- file.path(RESULTS, "ALST_master_evidence_table_quad_concordant.csv")
fwrite(master[quad_concordant == TRUE], OUT_QUAD)
cat("Wrote:", OUT_QUAD, "\n")
cat("=== Done ===\n")
