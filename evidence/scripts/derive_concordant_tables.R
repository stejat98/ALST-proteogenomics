#!/usr/bin/env Rscript
# Derive the concordance-filtered tables that the downstream clinical MR and the
# manuscript figures consume, from the master evidence table.
#
# Inputs :  results/ALST_master_evidence_table.csv   (evidence/scripts/master_evidence_table.R)
# Outputs:  results/ALST_master_evidence_table_triple_concordant.csv
#           results/SuppTable_sema_aggravated_lean_mass_proteins.csv
#
# Concordance definitions follow docs/METHODS_NATURE_MED_DRAFT.md. The flag
# columns themselves (mr_concordant, triple_concordant, *_sig, *_concordant) are
# computed in master_evidence_table.R; this script only applies the reporting
# filters and renames columns for the supplementary table.
#
# Usage: Rscript evidence/scripts/derive_concordant_tables.R

source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages(library(data.table))

master <- fread(require_input(file.path(RESULTS_DIR, "ALST_master_evidence_table.csv"),
                              "master evidence table"))

# --- Triple concordant, all three streams individually significant -----------
# PWAS direction agrees with both cis-MR tiers, and each stream clears its own
# threshold (PWAS Bonferroni < 0.05; ST10 FDR < 0.05; deCODE FDR < 0.05).
triple <- master[triple_concordant & pwas_sig & st10_sig & decode_sig]
triple_out <- file.path(RESULTS_DIR, "ALST_master_evidence_table_triple_concordant.csv")
fwrite(triple, triple_out)
cat("Triple concordant (PWAS = ST10 = deCODE, all significant):", nrow(triple), "\n")
cat("  ->", triple_out, "\n")

# --- Semaglutide-aggravated lean-mass proteins -------------------------------
# Direction-concordant across PWAS and both MR tiers, PWAS Bonferroni
# significant, and semaglutide moves the protein the wrong way for lean mass in
# at least one STEP trial (P < 0.05, direction opposite to the PWAS effect).
# MR significance is deliberately not required: the point of this table is the
# trial-direction conflict, not the strength of the genetic evidence.
sema <- master[triple_concordant & pwas_sig & any_step_concordant]

# Reporting precision: effect sizes to 3 decimals, standard errors to 4,
# P-values and FDRs to 3 significant figures.
sema_out_dt <- data.table(
  Gene      = sema$gene,
  Mechanism = fifelse(sema$pwas_dir == "-",
                      "Semaglutide raises a lean-mass-harmful protein",
                      "Semaglutide lowers a lean-mass-beneficial protein"),
  PWAS_Beta          = round(sema$pwas_beta, 3),
  PWAS_SE            = round(sema$pwas_se, 4),
  PWAS_P             = signif(sema$pwas_pval, 3),
  PWAS_N             = sema$pwas_n,
  PWAS_Bonferroni_P  = signif(sema$pwas_bonf, 3),
  UKB_PPP_MR_Method        = sema$st10_method,
  UKB_PPP_MR_N_Instruments = sema$st10_nsnp,
  UKB_PPP_MR_Beta          = round(sema$st10_beta, 3),
  UKB_PPP_MR_SE            = round(sema$st10_se, 4),
  UKB_PPP_MR_P             = signif(sema$st10_pval, 3),
  UKB_PPP_MR_FDR           = signif(sema$st10_fdr, 3),
  deCODE_MR_Method        = sema$decode_method,
  deCODE_MR_N_Instruments = sema$decode_nsnp,
  deCODE_MR_Beta          = round(sema$decode_beta, 3),
  deCODE_MR_SE            = round(sema$decode_se, 4),
  deCODE_MR_P             = signif(sema$decode_pval, 3),
  deCODE_MR_FDR           = signif(sema$decode_fdr, 3),
  deCODE_Steiger_Correct_Direction = sema$decode_steiger_correct,
  STEP1_Semaglutide_Beta = round(sema$step1_beta, 3),
  STEP1_Semaglutide_SE   = round(sema$step1_se, 4),
  STEP1_Semaglutide_P    = signif(sema$step1_pval, 3),
  STEP2_Semaglutide_Beta = round(sema$step2_beta, 3),
  STEP2_Semaglutide_SE   = round(sema$step2_se, 4),
  STEP2_Semaglutide_P    = signif(sema$step2_pval, 3),
  PWAS_Effect_on_ALST    = fifelse(sema$pwas_dir == "-", "Harmful", "Beneficial")
)
# Largest observational effect on lean mass first, ties broken by signed effect.
# A handful of proteins whose rounded effect sizes tie exactly may appear in a
# different order than the archived table; the values themselves are identical.
sema_out_dt[, c("..mag", "..signed") := .(-abs(PWAS_Beta), -PWAS_Beta)]
setorder(sema_out_dt, ..mag, ..signed)
sema_out_dt[, c("..mag", "..signed") := NULL]

sema_out <- file.path(RESULTS_DIR, "SuppTable_sema_aggravated_lean_mass_proteins.csv")
fwrite(sema_out_dt, sema_out)
cat("\nSemaglutide-aggravated lean-mass proteins:", nrow(sema_out_dt), "\n")
print(table(sema_out_dt$Mechanism))
cat("  ->", sema_out, "\n")
