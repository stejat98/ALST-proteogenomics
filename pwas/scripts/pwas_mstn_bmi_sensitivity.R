#!/usr/bin/env Rscript
# MSTN/GDF8 ALST PWAS: BMI-adjusted vs NOT, on the identical canonical scale.
# Mirrors pwas_alst_all_proteins.R exactly but for protein_x.1769 only, fitting
# the model twice: (A) with BMI (canonical) and (B) dropping only the BMI term.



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
PROT          <- "protein_x.1769"   # MSTN / GDF8 (coding 1769)
OUT_CSV       <- file.path(RESULTS_DIR, "MSTN_ALST_PWAS_BMI_sensitivity.csv")

cat("=== MSTN ALST PWAS: BMI-adjusted vs not (canonical scale) ===\n")

main_df <- readRDS(MAIN_RDS)
setDT(main_df)
cat("Main rows:", format(nrow(main_df), big.mark = ","), "\n")

load(PROT_EIDS_RDS)
olink_eids <- if (exists("olink_eids_for_proteins_gwas")) olink_eids_for_proteins_gwas else
  get(grep("eid|EID|olink", ls(), ignore.case = TRUE, value = TRUE)[1])

if (!"f.23129.0.0" %in% names(main_df)) {
  ukb_cols <- fst::read.fst(UKB34521_FST, columns = c("f.eid", "f.23129.0.0"))
  setDT(ukb_cols); setnames(ukb_cols, "f.eid", "eid")
  main_df <- merge(main_df, ukb_cols, by = "eid", all.x = TRUE)
  rm(ukb_cols); invisible(gc())
}

if (!"ALST" %in% names(main_df)) {
  main_df[, ALST := 0.958 * as.numeric(f.23129.0.0) - 0.166 * as.numeric(x.sex) - 0.308]
}

df <- main_df[eid %in% olink_eids]
rm(main_df); invisible(gc())
cat("Olink subsample rows:", format(nrow(df), big.mark = ","), "\n")

load(ADJ_FILE)
adjustments <- unique(c(adjustments, "x.738"))
base_covars <- intersect(adjustments, names(df))
base_covars <- unique(c(base_covars, "GlycemicStatus"))   # NO BMI here

if ("GlycemicStatus" %in% names(df)) df[, GlycemicStatus := factor(GlycemicStatus)]
if ("f.54.0.0" %in% names(df))       df[, `f.54.0.0` := factor(`f.54.0.0`)]

stopifnot(PROT %in% names(df))

fit_model <- function(covars, label) {
  fml <- as.formula(paste0("ALST ~ I(scale(", PROT, ")) + ", paste(covars, collapse = " + ")))
  fit <- lm(fml, data = df, na.action = na.exclude)
  tf  <- as.data.table(tidy(fit))
  row <- tf[grepl("^I\\(scale", term)]
  row[, `:=`(model = label, N = nobs(fit))]
  row[, .(model, term, estimate, std.error, statistic, p.value, N)]
}

covars_adj <- unique(c(base_covars, "BMI"))   # canonical (with BMI)
res <- rbindlist(list(
  fit_model(covars_adj,  "adj_BMI_GlycStatus (canonical)"),
  fit_model(base_covars, "GlycStatus_only (NO BMI)")
))

cat("\n================ MSTN (protein_x.1769) -> ALST(kg) ================\n")
print(res)
fwrite(res, OUT_CSV)
cat("\nWrote:", OUT_CSV, "\n")
