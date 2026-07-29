#!/usr/bin/env Rscript
# Two-sample MR: ST10 cis-pQTL instruments → FinnGen clinical endpoints via OpenGWAS.
#
# Design:
#   Exposure: UKB-PPP ST10 cis-pQTLs (Sun et al. Nature 2023)
#   Outcome:  FinnGen R10 via OpenGWAS API (Finnish; zero UKB overlap)
#   Proteins: 56 semaglutide-aggravated + 25 triple-concordant + 7 quad-concordant
#
# Endpoints:
#   1. Hip fracture    — finn-b-S14_HIPFX
#   2. Falls           — finn-b-FALL
#   3. Osteoporosis    — finn-b-M13_OSTEOPOROSIS
#   4. Type 2 diabetes — finn-b-E4_DM2
#
# Auth: set OPENGWAS_JWT env var before running.
#
# Usage: Rscript mr_st10_to_clinical_endpoints.R



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(TwoSampleMR)
  library(ieugwasr)
})

SEMA_FILE  <- file.path(RESULTS_DIR, "SuppTable_sema_aggravated_lean_mass_proteins.csv")
TRIPLE_FILE <- file.path(RESULTS_DIR, "ALST_master_evidence_table_triple_concordant.csv")
QUAD_FILE  <- file.path(RESULTS_DIR, "ALST_master_evidence_table_quad_concordant.csv")
OUT_DIR    <- file.path(RESULTS_DIR, "mr_clinical_endpoints")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# OpenGWAS JWT
JWT <- trimws(Sys.getenv("OPENGWAS_JWT", ""))
if (!nzchar(JWT)) {
  JWT <- trimws(Sys.getenv("OPENGWAS_AUTH_TOKEN", ""))
}
if (!nzchar(JWT)) {
  stop("OPENGWAS_JWT env var is required. Get a token at https://api.opengwas.io/")
}

ENDPOINTS <- c(
  "Hip_fracture"  = "finn-b-S14_HIPFX",
  "Falls"         = "finn-b-FALL",
  "Osteoporosis"  = "finn-b-M13_OSTEOPOROSIS",
  "T2D"           = "finn-b-E4_DM2"
)

cat("=== Clinical endpoint MR: ST10 cis-pQTL → FinnGen (OpenGWAS) ===\n")
cat("Output:", OUT_DIR, "\n")
cat("Endpoints:", paste(names(ENDPOINTS), collapse = ", "), "\n\n")

# ── 1. Load protein lists ─────────────────────────────────────────────────
sema <- fread(SEMA_FILE)
sema_genes <- sema$Gene

triple <- fread(TRIPLE_FILE)
triple_genes <- triple$gene

quad <- fread(QUAD_FILE)
quad_genes <- quad$gene

all_genes <- unique(c(sema_genes, triple_genes, quad_genes))
cat("Semaglutide-aggravated:", length(sema_genes), "\n")
cat("Triple-concordant:", length(triple_genes), "\n")
cat("Quad-concordant:", length(quad_genes), "\n")
cat("Total unique proteins:", length(all_genes), "\n\n")

# ── 2. Load ST10 cis instruments ──────────────────────────────────────────
cat("Loading ST10 cis-pQTLs...\n")
st10 <- as.data.table(read_excel(ST10_FILE, sheet = "ST10", skip = 3))
setnames(st10, c("Variant ID (CHROM:GENPOS (hg37):A0:A1:imp:v1)"), c("VariantID"))
cis <- st10[`cis/trans` == "cis" & rsID != "-" & !is.na(rsID)]
cis[, c("vid_chr", "vid_pos", "vid_a0", "vid_a1") := tstrsplit(VariantID, ":", keep = 1:4)]

cis_available <- cis[`Assay Target` %in% all_genes]
run_genes <- unique(cis_available[["Assay Target"]])
cat("Proteins with ST10 cis instruments:", length(run_genes), "of", length(all_genes), "\n")

missing <- setdiff(all_genes, run_genes)
if (length(missing) > 0) {
  cat("Skipped (no ST10 cis instrument):", paste(missing, collapse = ", "), "\n")
}

all_rsids <- unique(cis_available$rsID)
all_rsids <- all_rsids[grepl("^rs[0-9]", all_rsids)]
cat("Unique instrument rsIDs:", length(all_rsids), "\n\n")

# ── 3. Query all outcomes from OpenGWAS (batch) ──────────────────────────
cat("Querying OpenGWAS for all endpoints (", length(all_rsids), " SNPs × ",
    length(ENDPOINTS), " outcomes)...\n", sep = "")

outcome_ids <- unname(ENDPOINTS)

outcome_dat_all <- tryCatch(
  extract_outcome_data(
    snps       = all_rsids,
    outcomes   = outcome_ids,
    proxies    = TRUE,
    opengwas_jwt = JWT
  ),
  error = function(e) {
    cat("[ERROR] OpenGWAS extract_outcome_data failed:", conditionMessage(e), "\n")
    cat("Retrying endpoints individually...\n")
    results <- list()
    for (oid in outcome_ids) {
      cat("  Trying", oid, "...\n")
      r <- tryCatch(
        extract_outcome_data(snps = all_rsids, outcomes = oid,
                             proxies = TRUE, opengwas_jwt = JWT),
        error = function(e2) { cat("    Failed:", conditionMessage(e2), "\n"); NULL }
      )
      if (!is.null(r) && nrow(r) > 0) results[[length(results) + 1]] <- r
    }
    if (length(results) > 0) do.call(rbind, results) else NULL
  }
)

if (is.null(outcome_dat_all) || nrow(outcome_dat_all) == 0) {
  stop("No outcome data retrieved from OpenGWAS. Check JWT token and endpoint IDs.")
}

cat("Total outcome rows retrieved:", nrow(outcome_dat_all), "\n")
cat("Endpoints found:", paste(unique(outcome_dat_all$id.outcome), collapse = ", "), "\n")
for (oid in outcome_ids) {
  n <- sum(outcome_dat_all$id.outcome == oid, na.rm = TRUE)
  cat("  ", oid, ":", n, "SNPs\n")
}
cat("\n")

# Map OpenGWAS IDs back to friendly labels
id_to_label <- setNames(names(ENDPOINTS), ENDPOINTS)

# ── 4. Run MR per endpoint × protein ─────────────────────────────────────
ALL_MR   <- list()
ALL_INST <- list()

for (ep_label in names(ENDPOINTS)) {
  ep_id <- ENDPOINTS[ep_label]

  cat(strrep("=", 70), "\n")
  cat("Endpoint:", ep_label, "(", ep_id, ")\n")

  ep_outcome <- outcome_dat_all[outcome_dat_all$id.outcome == ep_id, , drop = FALSE]
  if (nrow(ep_outcome) == 0) {
    cat("  No outcome SNPs for this endpoint. Skipping.\n\n")
    next
  }

  n_done <- 0
  n_fail <- 0

  for (g in run_genes) {
    inst <- cis_available[`Assay Target` == g]

    exp_dat <- data.frame(
      SNP = inst$rsID,
      beta.exposure = as.numeric(inst$BETA),
      se.exposure   = as.numeric(inst$SE),
      pval.exposure = 10^(-as.numeric(inst[["log10(p)"]])),
      effect_allele.exposure = inst$vid_a1,
      other_allele.exposure  = inst$vid_a0,
      eaf.exposure  = as.numeric(inst$A1FREQ),
      exposure      = g,
      id.exposure   = g,
      stringsAsFactors = FALSE
    )

    out_sub <- ep_outcome[ep_outcome$SNP %in% exp_dat$SNP, , drop = FALSE]
    if (nrow(out_sub) == 0) { n_fail <- n_fail + 1; next }

    har <- tryCatch(
      suppressMessages(harmonise_data(exp_dat, out_sub, action = 2)),
      error = function(e) NULL
    )
    if (is.null(har) || sum(har$mr_keep) == 0) { n_fail <- n_fail + 1; next }
    har <- har[har$mr_keep, ]

    # Instrument info
    inst_info <- har[, c("SNP", "beta.exposure", "se.exposure", "pval.exposure",
                          "beta.outcome", "se.outcome", "pval.outcome",
                          "effect_allele.exposure", "other_allele.exposure", "eaf.exposure")]
    inst_info$gene <- g
    inst_info$endpoint <- ep_label
    inst_info$F_stat <- (inst_info$beta.exposure / inst_info$se.exposure)^2
    ALL_INST[[length(ALL_INST) + 1]] <- inst_info

    res <- tryCatch(suppressMessages(mr(har)), error = function(e) NULL)
    if (is.null(res) || nrow(res) == 0) { n_fail <- n_fail + 1; next }

    res$gene     <- g
    res$endpoint <- ep_label

    # Sensitivity for multi-SNP
    if (nrow(har) >= 2) {
      het <- tryCatch(mr_heterogeneity(har), error = function(e) NULL)
      plt <- tryCatch(mr_pleiotropy_test(har), error = function(e) NULL)
      if (!is.null(het)) { res$Q <- het$Q[1]; res$Q_pval <- het$Q_pval[1] }
      if (!is.null(plt)) res$egger_intercept_pval <- plt$pval[1]
    }

    # Steiger
    stg <- tryCatch(directionality_test(har), error = function(e) NULL)
    if (!is.null(stg)) {
      res$steiger_correct_direction <- stg$correct_causal_direction[1]
      res$steiger_pval <- stg$steiger_pval[1]
    }

    res$is_sema_aggravated   <- g %in% sema_genes
    res$is_triple_concordant <- g %in% triple_genes
    res$is_quad_concordant   <- g %in% quad_genes

    ALL_MR[[length(ALL_MR) + 1]] <- res
    n_done <- n_done + 1
  }

  cat("  Completed:", n_done, "| Skipped:", n_fail, "\n\n")
}

# ── 5. Save results ──────────────────────────────────────────────────────
cat(strrep("=", 70), "\n")

if (length(ALL_MR) > 0) {
  mr_dt   <- rbindlist(ALL_MR, fill = TRUE)
  inst_dt <- rbindlist(ALL_INST, fill = TRUE)

  mr_dt[, mr_fdr  := p.adjust(pval, method = "BH"),        by = .(endpoint, method)]
  mr_dt[, mr_bonf := p.adjust(pval, method = "bonferroni"), by = .(endpoint, method)]

  primary <- mr_dt[method %in% c("Wald ratio", "Inverse variance weighted")]

  fwrite(mr_dt,   file.path(OUT_DIR, "mr_clinical_all_methods.csv"))
  fwrite(primary, file.path(OUT_DIR, "mr_clinical_primary.csv"))
  fwrite(inst_dt, file.path(OUT_DIR, "mr_clinical_instruments.csv"))

  for (ep_label in unique(primary$endpoint)) {
    fwrite(primary[endpoint == ep_label],
           file.path(OUT_DIR, paste0("mr_clinical_primary_", ep_label, ".csv")))
  }

  cat("\n=== RESULTS SUMMARY ===\n")
  for (ep_label in unique(primary$endpoint)) {
    ep_sub <- primary[endpoint == ep_label]
    cat("\n", ep_label, ":\n", sep = "")
    cat("  Proteins tested:  ", uniqueN(ep_sub$gene), "\n")
    cat("  Nominal P < 0.05: ", sum(ep_sub$pval < 0.05), "\n")
    cat("  FDR < 0.05:       ", sum(ep_sub$mr_fdr < 0.05, na.rm = TRUE), "\n")
    cat("  Bonferroni < 0.05:", sum(ep_sub$mr_bonf < 0.05, na.rm = TRUE), "\n")

    quad_hits <- ep_sub[gene %in% quad_genes & pval < 0.05]
    if (nrow(quad_hits) > 0) {
      cat("  ** Quad-concordant hits (P < 0.05):\n")
      for (j in seq_len(nrow(quad_hits))) {
        cat(sprintf("     %s: β = %.3f, P = %.2e\n",
                    quad_hits$gene[j], quad_hits$b[j], quad_hits$pval[j]))
      }
    }
  }

  cat("\nInstrument F-statistics:\n")
  cat("  Mean:   ", round(mean(inst_dt$F_stat, na.rm = TRUE), 1), "\n")
  cat("  Median: ", round(median(inst_dt$F_stat, na.rm = TRUE), 1), "\n")
  cat("  F < 10: ", sum(inst_dt$F_stat < 10, na.rm = TRUE), "/", nrow(inst_dt), "\n")
} else {
  cat("\nNo MR results produced.\n")
}

cat("\nOutput:", OUT_DIR, "\n")
cat("=== Done ===\n")
