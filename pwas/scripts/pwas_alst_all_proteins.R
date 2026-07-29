#!/usr/bin/env Rscript
# ALST PWAS: all ~2923 Olink proteins (full panel, not just validated subset).
# Model: ALST ~ I(scale(protein)) + age + sex + centre + PCs1-40 + income + BMI + GlycemicStatus
# Sample: Olink proteomics subsample, all glycemic groups pooled.
#
# Optional sensitivity: set ALST_PWAS_ADJUST_HBA1C=1 to add continuous HbA1c.
#
# Usage:
#   Rscript alst_paper/scripts/pwas_alst_all_proteins.R
#   sbatch  alst_paper/scripts/submit_pwas_alst_all_proteins.sh



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(broom)
})

MAIN_RDS      <- PEWAS_DATA_RDS
PROT_EIDS_RDS <- OLINK_EIDS_RDS
UKB34521_FST  <- UKB_MAIN_FST
ADJ_FILE      <- ADJUSTMENTS_RDATA

ADJUST_HBA1C <- Sys.getenv("ALST_PWAS_ADJUST_HBA1C", "0") == "1"

OUT_DIR <- Sys.getenv(
  "ALST_PWAS_OUTDIR",
  RESULTS_DIR
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

suffix <- if (ADJUST_HBA1C) "_adj_BMI_GlycStatus_HbA1c" else "_adj_BMI_GlycStatus"
OUT_CSV <- file.path(OUT_DIR, paste0("ALST_PWAS_all_proteins", suffix, ".csv"))

cat("=== ALST PWAS — full Olink panel (~2923 proteins) ===\n")
cat("Sensitivity HbA1c adjustment:", ADJUST_HBA1C, "\n")
cat("Output:", OUT_CSV, "\n\n")

# --- Load main data ---
cat("Loading main phenotype/covariate dataframe...\n")
main_df <- readRDS(MAIN_RDS)
setDT(main_df)
cat("  Rows:", format(nrow(main_df), big.mark = ","), " Cols:", ncol(main_df), "\n")

# --- Olink EIDs ---
cat("Loading proteomics EIDs...\n")
load(PROT_EIDS_RDS)
if (exists("olink_eids_for_proteins_gwas")) {
  olink_eids <- olink_eids_for_proteins_gwas
} else {
  eid_var <- grep("eid|EID|olink", ls(), ignore.case = TRUE, value = TRUE)
  olink_eids <- get(eid_var[1])
}
cat("  Olink EIDs:", format(length(olink_eids), big.mark = ","), "\n")

# --- Compute ALST if needed ---
if (!"f.23129.0.0" %in% names(main_df)) {
  cat("Merging f.23129.0.0 from ukb34521.fst...\n")
  ukb_cols <- fst::read.fst(UKB34521_FST, columns = c("f.eid", "f.23129.0.0"))
  setDT(ukb_cols)
  setnames(ukb_cols, "f.eid", "eid")
  main_df <- merge(main_df, ukb_cols, by = "eid", all.x = TRUE)
  rm(ukb_cols); invisible(gc())
}

if (!"ALST" %in% names(main_df)) {
  main_df[, ALST := 0.958 * as.numeric(f.23129.0.0) - 0.166 * as.numeric(x.sex) - 0.308]
  cat("Computed ALST. Non-NA:", format(sum(!is.na(main_df$ALST)), big.mark = ","), "\n")
}

# --- Subset to Olink participants ---
df <- main_df[eid %in% olink_eids]
cat("Olink subsample rows:", format(nrow(df), big.mark = ","), "\n")
rm(main_df); invisible(gc())

# --- Covariates ---
load(ADJ_FILE)
adjustments <- unique(c(adjustments, "x.738"))

covar_cols <- intersect(adjustments, names(df))
covar_cols <- unique(c(covar_cols, "BMI", "GlycemicStatus"))
if (ADJUST_HBA1C) covar_cols <- unique(c(covar_cols, "HbA1c"))

missing_covars <- setdiff(covar_cols, names(df))
if (length(missing_covars) > 0L) {
  cat("WARNING: missing covariates:", paste(missing_covars, collapse = ", "), "\n")
  covar_cols <- setdiff(covar_cols, missing_covars)
}

cat("\nCovariates (", length(covar_cols), "):\n", sep = "")
cat(paste(" ", covar_cols, collapse = "\n"), "\n\n")

# Ensure GlycemicStatus is factor
if ("GlycemicStatus" %in% names(df)) {
  df[, GlycemicStatus := factor(GlycemicStatus)]
}

# Ensure f.54.0.0 (assessment centre) is factor
if ("f.54.0.0" %in% names(df)) {
  df[, `f.54.0.0` := factor(`f.54.0.0`)]
}

# --- Identify protein columns ---
all_protein_cols <- grep("^protein_x\\.[0-9]+$", names(df), value = TRUE)
cat("Protein columns found:", length(all_protein_cols), "\n\n")

# --- Build RHS formula (without protein term — added per loop) ---
rhs_covars <- paste(covar_cols, collapse = " + ")

# --- Run regressions ---
cat("Running ALST ~ I(scale(protein)) + covariates for", length(all_protein_cols), "proteins...\n")
cat(strrep("=", 70), "\n")

results <- vector("list", length(all_protein_cols))
t0 <- proc.time()[3]

for (i in seq_along(all_protein_cols)) {
  prot <- all_protein_cols[i]

  fml <- as.formula(paste0("ALST ~ I(scale(", prot, ")) + ", rhs_covars))

  fit <- tryCatch(
    lm(fml, data = df, na.action = na.exclude),
    error = function(e) NULL
  )

  if (is.null(fit)) {
    if (i %% 500 == 0) cat("  [", i, "/", length(all_protein_cols), "] ", prot, " — FAILED\n", sep = "")
    next
  }

  tidy_fit <- tryCatch(tidy(fit), error = function(e) NULL)
  if (is.null(tidy_fit) || nrow(tidy_fit) == 0) next

  tidy_fit$Phenotype  <- "ALST"
  tidy_fit$SampleSize <- nobs(fit)
  tidy_fit$Exposure   <- prot

  results[[i]] <- tidy_fit

  if (i %% 100 == 0) {
    elapsed <- proc.time()[3] - t0
    rate <- i / elapsed
    eta <- (length(all_protein_cols) - i) / rate
    cat(sprintf("  [%d/%d] %s  N=%d  elapsed=%.0fs  ETA=%.0fs\n",
                i, length(all_protein_cols), prot, nobs(fit), elapsed, eta))
    invisible(gc())
  }
}

cat(strrep("=", 70), "\n")

# --- Combine and write ---
out <- rbindlist(results, fill = TRUE)
cat("Total result rows:", format(nrow(out), big.mark = ","), "\n")

n_proteins_ok <- length(unique(out$Exposure))
cat("Proteins with results:", n_proteins_ok, "\n")

# Add FDR and Bonferroni for the protein term rows
protein_rows <- grepl("^I\\(scale\\(protein_x", out$term)
out[protein_rows, FDR := p.adjust(p.value, method = "BH")]
out[protein_rows, Bonferroni := p.adjust(p.value, method = "bonferroni")]

n_fdr <- sum(out$FDR < 0.05, na.rm = TRUE)
n_bonf <- sum(out$Bonferroni < 0.05, na.rm = TRUE)
cat("\nProtein term significance:\n")
cat("  FDR < 0.05:", n_fdr, "/", sum(protein_rows), "\n")
cat("  Bonferroni < 0.05:", n_bonf, "/", sum(protein_rows), "\n")

fwrite(out, OUT_CSV)
cat("\nWrote:", OUT_CSV, "\n")

elapsed_total <- proc.time()[3] - t0
cat(sprintf("Total time: %.1f min\n", elapsed_total / 60))
cat("=== Done ===\n")
