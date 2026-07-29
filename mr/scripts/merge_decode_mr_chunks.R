#!/usr/bin/env Rscript
# Merge deCODE MR chunk outputs and apply final multiple-testing correction.



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

library(data.table)

OUT_DIR <- file.path(RESULTS_DIR, "mr_decode_cis_to_alst")

merge_chunks <- function(pattern, out_name) {
  files <- list.files(OUT_DIR, pattern = pattern, full.names = TRUE)
  files <- files[grepl("_chunk", files)]
  if (length(files) == 0) { cat("No files for:", pattern, "\n"); return(NULL) }
  cat(sprintf("Merging %d files for %s\n", length(files), out_name))
  dt <- rbindlist(lapply(files, fread), fill = TRUE)
  cat("  Total rows:", nrow(dt), "\n")
  dt
}

# Merge MR results
mr_dt <- merge_chunks("mr_decode_cis_alst_all_methods_chunk", "all_methods")
if (!is.null(mr_dt) && nrow(mr_dt) > 0) {
  mr_dt[, mr_fdr := p.adjust(pval, method = "BH"), by = method]
  mr_dt[, mr_bonf := p.adjust(pval, method = "bonferroni"), by = method]
  fwrite(mr_dt, file.path(OUT_DIR, "mr_decode_cis_alst_all_methods.csv"))

  wald <- mr_dt[method == "Wald ratio"]
  ivw <- mr_dt[method == "Inverse variance weighted"]
  primary <- rbind(wald, ivw)
  fwrite(primary, file.path(OUT_DIR, "mr_decode_cis_alst_primary.csv"))

  cat("\n=== Final merged results ===\n")
  cat("Proteins with MR results:", uniqueN(mr_dt$gene), "\n")
  cat("Wald ratio results:", nrow(wald), "\n")
  cat("IVW results:", nrow(ivw), "\n")
  cat("Primary nominal P < 0.05:", sum(primary$pval < 0.05), "\n")
  cat("Primary FDR < 0.05:", sum(primary$mr_fdr < 0.05, na.rm = TRUE), "\n")
  cat("Primary Bonferroni < 0.05:", sum(primary$mr_bonf < 0.05, na.rm = TRUE), "\n")
  cat("\nMethods breakdown:\n")
  print(mr_dt[, .N, by = method][order(-N)])
}

# Merge instruments
inst_dt <- merge_chunks("mr_decode_cis_alst_instruments_chunk", "instruments")
if (!is.null(inst_dt) && nrow(inst_dt) > 0) {
  fwrite(inst_dt, file.path(OUT_DIR, "mr_decode_cis_alst_instruments.csv"))
  cat("\nInstrument stats:\n")
  cat("  Total instruments:", nrow(inst_dt), "\n")
  cat("  Mean F-stat:", round(mean(inst_dt$F_stat, na.rm = TRUE), 1), "\n")
  cat("  Median F-stat:", round(median(inst_dt$F_stat, na.rm = TRUE), 1), "\n")
  cat("  F < 10:", sum(inst_dt$F_stat < 10, na.rm = TRUE), "/", nrow(inst_dt), "\n")
  multi <- inst_dt[, .N, by = gene][N >= 2]
  cat("  Proteins with >=2 instruments:", nrow(multi), "\n")
}

# Merge skipped
skip_dt <- merge_chunks("mr_decode_cis_alst_skipped_chunk", "skipped")
if (!is.null(skip_dt) && nrow(skip_dt) > 0) {
  fwrite(skip_dt, file.path(OUT_DIR, "mr_decode_cis_alst_skipped.csv"))
  cat("\nSkipped proteins:", nrow(skip_dt), "\n")
  print(skip_dt[, .N, by = reason][order(-N)])
}

cat("\nDone. Merged files in:", OUT_DIR, "\n")
