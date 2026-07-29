#!/usr/bin/env Rscript
# Linear EWAS: ALST ~ protein (scaled) + baseline adjustments + BMI
#
# Mirrors legacy EWAS() usage; ensures ALST from f.23129.0.0/x.sex and merges
# ukb34521 when appendicular FFM is absent from the PEWAS RDS.


# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

MAIN_RDS <- Sys.getenv(
  "MAPD_DATA_RDS",
  PEWAS_DATA_RDS
)
ADJ_RDATA <- Sys.getenv(
  "MAPD_ADJ_RDATA",
  ADJUSTMENTS_RDATA
)
UKB34521_FST <- Sys.getenv(
  "UKB34521_FST",
  UKB_MAIN_FST
)
LINEAR_PWAS <- Sys.getenv(
  "MAPD_LINEAR_FUNCTIONS",
  PEWAS_FUNCTIONS_R
)
VALIDATED_PROTEINS_CSV <- Sys.getenv(
  "MAPD_VALIDATED_PROTEINS_CSV",
  PROTEIN_ANNOT_CSV
)
OUT_PREFIX <- Sys.getenv(
  "MAPD_OUT_ALST_EWAS",
  file.path(PEWAS_DIR, "ALST_linear_regression_proteomic_glm_results_adjust_all_glycemic_group_adj_BMI")
)

stopifnot(file.exists(MAIN_RDS), file.exists(ADJ_RDATA), file.exists(LINEAR_PWAS))
source(LINEAR_PWAS)

cat("Loading data...\n")
data <- readRDS(MAIN_RDS)
if (!is.data.table(data)) data <- as.data.table(data)

if (!"f.23129.0.0" %in% names(data) && requireNamespace("fst", quietly = TRUE) && file.exists(UKB34521_FST)) {
  cat("Merging ukb34521.fst for FFM...\n")
  ukb34521 <- fst::read.fst(
    UKB34521_FST,
    columns = c("f.eid", "f.74.0.0", "f.23129.0.0", "f.23101.0.0")
  )
  setDT(ukb34521)
  setnames(ukb34521, "f.eid", "eid")
  add_cols <- setdiff(names(ukb34521), "eid")
  add_cols <- add_cols[!add_cols %in% names(data)]
  if (length(add_cols) > 0L) {
    data <- merge(data, ukb34521[, c("eid", add_cols), with = FALSE], by = "eid", all.x = TRUE)
  }
}

if (!"ALST" %in% names(data) && all(c("f.23129.0.0", "x.sex") %in% names(data))) {
  data[, ALST := (0.958 * as.numeric(f.23129.0.0)) - (0.166 * as.numeric(x.sex)) - 0.308]
  cat("Computed ALST.\n")
}
if (!"ALST" %in% names(data)) {
  stop("ALST not available: need f.23129.0.0 and x.sex (merge ukb34521 or add ALST column).")
}

cat("Loading adjustments...\n")
load(ADJ_RDATA)
if (!exists("adjustments")) stop("Object 'adjustments' not found in ", ADJ_RDATA)

adjustments <- unique(c(adjustments, "x.738", "BMI"))
# Explicitly ensure BMI is in the model (user request)
if (!"BMI" %in% adjustments) {
  adjustments <- c(adjustments, "BMI")
}
adjustments <- unique(adjustments)

miss <- setdiff(adjustments, names(data))
if (length(miss) > 0L) {
  warning("Dropping missing adjustment columns: ", paste(miss, collapse = ", "))
  adjustments <- intersect(adjustments, names(data))
}

cat("Loading validated protein list...\n")
vp <- suppressWarnings(data.table::fread(VALIDATED_PROTEINS_CSV, fill = TRUE))
if ("Exposure" %in% names(vp)) {
  validated_proteins_unique_all_step1_step_2 <- unique(vp$Exposure)
} else if ("Exposure_UKB" %in% names(vp)) {
  validated_proteins_unique_all_step1_step_2 <- unique(vp$Exposure_UKB)
} else {
  stop("Need Exposure or Exposure_UKB in validated proteins CSV")
}
validated_proteins_unique_all_step1_step_2 <- validated_proteins_unique_all_step1_step_2[
  !is.na(validated_proteins_unique_all_step1_step_2) & validated_proteins_unique_all_step1_step_2 != ""
]
exposures <- intersect(validated_proteins_unique_all_step1_step_2, names(data))
cat(sprintf("Proteins to run: %d (of %d listed)\n", length(exposures), length(validated_proteins_unique_all_step1_step_2)))

cat("Running EWAS (linear): ALST ~ I(scale(protein)) + adjustments (incl. BMI)...\n")
cat("Output base: ", OUT_PREFIX, "\n", sep = "")

EWAS(
  data = data,
  depvar = "ALST",
  adjustments = adjustments,
  exposures = exposures,
  outFileName = OUT_PREFIX
)

rdsf <- paste0(OUT_PREFIX, ".RDS")
if (file.exists(rdsf)) {
  res <- readRDS(rdsf)
  if (requireNamespace("readr", quietly = TRUE)) {
    readr::write_csv(res, paste0(OUT_PREFIX, ".csv"))
  } else {
    write.csv(res, paste0(OUT_PREFIX, ".csv"), row.names = FALSE)
  }
  cat("Wrote ", rdsf, " and ", OUT_PREFIX, ".csv\n", sep = "")
}

cat("Done.\n")
print(sessionInfo())
