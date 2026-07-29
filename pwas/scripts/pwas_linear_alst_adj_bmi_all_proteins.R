#!/usr/bin/env Rscript
# Linear EWAS: ALST ~ ALL Olink protein_x.* + baseline adjustments + BMI
# Separate from validated-only run (pwas_linear_alst_adj_bmi.R).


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
OUT_PREFIX <- Sys.getenv(
  "MAPD_OUT_ALST_EWAS_ALL",
  file.path(PEWAS_DIR, "ALST_linear_regression_proteomic_glm_results_all_olink_adj_BMI")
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
adjustments <- unique(adjustments)

miss <- setdiff(adjustments, names(data))
if (length(miss) > 0L) {
  warning("Dropping missing adjustment columns: ", paste(miss, collapse = ", "))
  adjustments <- intersect(adjustments, names(data))
}

exposures <- grep("^protein_x\\.", names(data), value = TRUE)
cat(sprintf("Proteins to run (all Olink): %d\n", length(exposures)))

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
