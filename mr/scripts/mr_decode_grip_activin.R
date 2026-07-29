#!/usr/bin/env Rscript
# Two-sample MR: deCODE cis-pQTL -> UKB grip strength (OpenGWAS), restricted to the
# activin / TGF-beta pathway gene set (incumbent ligands + proxies + modulators).
#
# Purpose: benchmark the incumbent muscle-pharma axis (MSTN/GDF8, INHBB/activin B,
# and pathway modulators) against the candidate targets (ITIH3, HYAL1) on the same
# downstream grip-strength endpoint, using the identical deCODE->UKB design.
#
#   Exposure: deCODE Iceland SomaScan cis-pQTLs (Ferkingstad et al. 2021, N ~ 35K).
#   Outcome:  UKB hand grip strength via OpenGWAS (right = ukb-b-10215, left = ukb-a-374).
#   Zero sample overlap: Iceland vs UK.
#
# Auth: set OPENGWAS_JWT env var.



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
  library(ieugwasr)
})

GENE_POS_FILE <- GENCODE_GENES
OUT_DIR       <- file.path(RESULTS_DIR, "mr_decode_grip_activin")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Activin / TGF-beta axis: incumbent ligands, activin-B/ActRII proxies, antagonists,
# related TGF-beta ligand. (ACVR2A/ACVR2B receptors added if a deCODE aptamer exists.)
GENE_SET <- c("MSTN","GDF11","INHBB","INHBC","INHBA","FST","FSTL3",
              "WFIKKN1","WFIKKN2","TGFB1","ACVR2A","ACVR2B")

GRIP_GWAS_IDS <- c("Grip_right" = "ukb-b-10215", "Grip_left" = "ukb-a-374")
CIS_WINDOW <- 1e6
P_THRESH   <- 5e-8
P_FALLBACK <- 5e-6
PRUNE_KB   <- 500

JWT <- trimws(Sys.getenv("OPENGWAS_JWT", ""))
if (!nzchar(JWT)) JWT <- trimws(Sys.getenv("OPENGWAS_AUTH_TOKEN", ""))
if (!nzchar(JWT)) stop("OPENGWAS_JWT env var required.")

cat("=== deCODE cis-pQTL -> Grip strength (activin/TGF-beta axis) ===\n")
cat("Genes requested:", paste(GENE_SET, collapse = ", "), "\n")
cat("Output:", OUT_DIR, "\n\n")

# ---- Gene positions (GRCh38) ----
gene_pos <- fread(GENE_POS_FILE, header = FALSE,
                  col.names = c("chr", "tss", "start", "end", "gene"))
gene_pos[, chr := as.character(chr)]

# ---- deCODE file -> gene mapping (same parse logic as pipeline) ----
decode_files <- list.files(DECODE_DIR, pattern = "\\.txt\\.gz$", full.names = FALSE)
parse_decode_gene <- function(fn) {
  fn_core <- sub("^Proteomics_SMP_PC0_", "", fn)
  fn_core <- sub("_10032022\\.txt\\.gz$", "", fn_core)
  parts <- strsplit(fn_core, "_", fixed = TRUE)[[1]]
  if (length(parts) >= 3) parts[3] else NA_character_
}
decode_map <- data.table(
  file = decode_files,
  decode_gene = vapply(decode_files, parse_decode_gene, character(1))
)
decode_map <- decode_map[!is.na(decode_gene)]

run_genes <- intersect(GENE_SET, decode_map$decode_gene)
run_genes <- intersect(run_genes, gene_pos$gene)
run_genes <- sort(run_genes)
cat("Genes with deCODE file + position:", paste(run_genes, collapse = ", "), "\n")
missing <- setdiff(GENE_SET, run_genes)
if (length(missing) > 0) cat("No deCODE aptamer / position:", paste(missing, collapse = ", "), "\n")
cat("\n")

prune_distance <- function(dt, window_bp = PRUNE_KB * 1000) {
  if (nrow(dt) <= 1) return(dt)
  dt <- dt[order(Pval)]
  keep <- rep(FALSE, nrow(dt)); keep[1] <- TRUE
  for (i in 2:nrow(dt)) {
    same_chr <- which(keep & dt$chr_clean == dt$chr_clean[i])
    if (length(same_chr) == 0 ||
        all(abs(dt$Pos[i] - dt$Pos[same_chr]) > window_bp)) keep[i] <- TRUE
  }
  dt[keep]
}

ALL_EXP <- list(); SKIP_LOG <- list()

for (g in run_genes) {
  gp <- gene_pos[gene == g]; if (nrow(gp) > 1) gp <- gp[1]
  gene_chr <- paste0("chr", gp$chr); gene_tss <- gp$tss
  cis_start <- max(1, gene_tss - CIS_WINDOW); cis_end <- gene_tss + CIS_WINDOW

  dfile <- decode_map[decode_gene == g, file]; if (length(dfile) > 1) dfile <- dfile[1]
  full_path <- file.path(DECODE_DIR, dfile)

  cmd <- sprintf(
    "zcat '%s' | awk -F'\\t' 'NR==1 || ($1==\"%s\" && $2+0 >= %d && $2+0 <= %d)'",
    full_path, gene_chr, cis_start, cis_end)
  cis_raw <- tryCatch(fread(cmd = cmd), error = function(e) NULL)
  if (is.null(cis_raw) || nrow(cis_raw) == 0) {
    SKIP_LOG[[length(SKIP_LOG)+1]] <- data.table(gene = g, reason = "no_cis_snps"); next }

  cis_sig <- cis_raw[Pval < P_THRESH]
  if (nrow(cis_sig) == 0) cis_sig <- cis_raw[Pval < P_FALLBACK]
  if (nrow(cis_sig) == 0) {
    SKIP_LOG[[length(SKIP_LOG)+1]] <- data.table(gene = g, reason = "no_sig_cis"); next }

  cis_sig <- cis_sig[!is.na(rsids) & rsids != "" & grepl("^rs", rsids)]
  if (nrow(cis_sig) == 0) {
    SKIP_LOG[[length(SKIP_LOG)+1]] <- data.table(gene = g, reason = "no_rsids"); next }

  cis_sig[, chr_clean := sub("chr", "", Chrom)]
  cis_sig[, Pos := as.numeric(Pos)]
  pruned <- prune_distance(cis_sig)
  pruned <- pruned[!is.na(Beta) & !is.na(SE) & !is.na(rsids)]
  if (nrow(pruned) == 0) {
    SKIP_LOG[[length(SKIP_LOG)+1]] <- data.table(gene = g, reason = "no_valid_after_prune"); next }

  exp_dat <- data.frame(
    SNP = pruned$rsids,
    beta.exposure = as.numeric(pruned$Beta),
    se.exposure   = as.numeric(pruned$SE),
    pval.exposure = as.numeric(pruned$Pval),
    effect_allele.exposure = pruned$effectAllele,
    other_allele.exposure  = pruned$otherAllele,
    eaf.exposure  = as.numeric(pruned$ImpMAF),
    exposure = g, id.exposure = paste0(g, "_deCODE"),
    stringsAsFactors = FALSE)
  ALL_EXP[[length(ALL_EXP)+1]] <- exp_dat
  cat(sprintf("  %s: %d cis instrument(s)\n", g, nrow(pruned)))
}

if (length(ALL_EXP) == 0) stop("No instruments extracted.")
all_exp <- do.call(rbind, ALL_EXP)
all_rsids <- unique(all_exp$SNP)
cat("\nTotal instruments:", nrow(all_exp), "across", length(unique(all_exp$exposure)), "proteins\n\n")

cat("Querying OpenGWAS grip outcomes (", length(all_rsids), "SNPs)...\n", sep = "")
outcome_dat <- tryCatch(
  extract_outcome_data(snps = all_rsids, outcomes = unname(GRIP_GWAS_IDS),
                       proxies = TRUE, opengwas_jwt = JWT),
  error = function(e) {
    cat("[ERROR] batch failed:", conditionMessage(e), "- trying individually\n")
    res <- list()
    for (oid in GRIP_GWAS_IDS) {
      r <- tryCatch(extract_outcome_data(snps = all_rsids, outcomes = oid,
                                         proxies = TRUE, opengwas_jwt = JWT),
                    error = function(e2) { cat("  failed", oid, "\n"); NULL })
      if (!is.null(r) && nrow(r) > 0) res[[length(res)+1]] <- r
    }
    if (length(res) > 0) do.call(rbind, res) else NULL
  })
if (is.null(outcome_dat) || nrow(outcome_dat) == 0) stop("No outcome data from OpenGWAS.")

MR_ALL <- list(); INST_ALL <- list()
for (oid in unique(outcome_dat$id.outcome)) {
  oid_label <- names(GRIP_GWAS_IDS)[GRIP_GWAS_IDS == oid]
  if (length(oid_label) == 0) oid_label <- oid
  out_this <- outcome_dat[outcome_dat$id.outcome == oid, , drop = FALSE]

  for (g in unique(all_exp$exposure)) {
    exp_g <- all_exp[all_exp$exposure == g, ]
    out_g <- out_this[out_this$SNP %in% exp_g$SNP, , drop = FALSE]
    if (nrow(out_g) == 0) next
    har <- tryCatch(suppressMessages(harmonise_data(exp_g, out_g, action = 2)),
                    error = function(e) NULL)
    if (is.null(har) || sum(har$mr_keep) == 0) next
    har <- har[har$mr_keep, ]

    inst <- har[, c("SNP","beta.exposure","se.exposure","pval.exposure",
                    "beta.outcome","se.outcome","pval.outcome",
                    "effect_allele.exposure","other_allele.exposure","eaf.exposure")]
    inst$gene <- g; inst$outcome <- oid_label; inst$outcome_id <- oid
    inst$F_stat <- (inst$beta.exposure / inst$se.exposure)^2
    INST_ALL[[length(INST_ALL)+1]] <- inst

    res <- tryCatch(suppressMessages(mr(har)), error = function(e) NULL)
    if (is.null(res) || nrow(res) == 0) next
    res$gene <- g; res$outcome_label <- oid_label
    if (nrow(har) >= 2) {
      het <- tryCatch(mr_heterogeneity(har), error = function(e) NULL)
      plt <- tryCatch(mr_pleiotropy_test(har), error = function(e) NULL)
      if (!is.null(het)) { res$Q <- het$Q[1]; res$Q_pval <- het$Q_pval[1] }
      if (!is.null(plt)) res$egger_intercept_pval <- plt$pval[1]
    }
    stg <- tryCatch(directionality_test(har), error = function(e) NULL)
    if (!is.null(stg)) {
      res$steiger_correct_direction <- stg$correct_causal_direction[1]
      res$steiger_pval <- stg$steiger_pval[1]
    }
    MR_ALL[[length(MR_ALL)+1]] <- res
  }
}

if (length(MR_ALL) == 0) { cat("\nNo MR results produced.\n"); quit(save = "no") }

mr_dt   <- rbindlist(MR_ALL, fill = TRUE)
inst_dt <- rbindlist(INST_ALL, fill = TRUE)
primary <- mr_dt[method %in% c("Wald ratio", "Inverse variance weighted")]

fwrite(mr_dt,   file.path(OUT_DIR, "mr_decode_grip_activin_all_methods.csv"))
fwrite(primary, file.path(OUT_DIR, "mr_decode_grip_activin_primary.csv"))
fwrite(inst_dt, file.path(OUT_DIR, "mr_decode_grip_activin_instruments.csv"))
if (length(SKIP_LOG) > 0)
  fwrite(rbindlist(SKIP_LOG), file.path(OUT_DIR, "mr_decode_grip_activin_skipped.csv"))

cat("\n=== PRIMARY RESULTS ===\n")
print(primary[order(outcome_label, gene),
              .(gene, outcome_label, method, nsnp, b = round(b,5),
                se = round(se,5), pval = signif(pval,3))])
cat("\nOutput:", OUT_DIR, "\n=== Done ===\n")
