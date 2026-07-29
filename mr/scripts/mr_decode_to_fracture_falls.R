#!/usr/bin/env Rscript
# Two-sample MR: deCODE cis-pQTL → FinnGen fracture / falls (local files).
#
# Design:
#   Exposure: deCODE Iceland SomaScan cis-pQTLs (N ≈ 35K; Ferkingstad et al. 2021).
#   Outcome:  FinnGen R10 — Falls (FALLS), Osteoporosis (M13_OSTEOPOROSIS),
#             Fracture of femur (ST19_FRACT_FEMUR).
#   Zero sample overlap: Iceland vs Finland.
#
#   Proteins: 56 semaglutide-aggravated + 25 triple-concordant + 7 quad-concordant.



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
})

GENE_POS_FILE  <- GENCODE_GENES
SEMA_FILE      <- file.path(RESULTS_DIR, "SuppTable_sema_aggravated_lean_mass_proteins.csv")
TRIPLE_FILE    <- file.path(RESULTS_DIR, "ALST_master_evidence_table_triple_concordant.csv")
QUAD_FILE      <- file.path(RESULTS_DIR, "ALST_master_evidence_table_quad_concordant.csv")
OUT_DIR        <- file.path(RESULTS_DIR, "mr_decode_fracture_falls")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

OUTCOME_FILES  <- c(
  "Falls"          = file.path(FINNGEN_DIR, "finngen_R10_FALLS.gz"),
  "Osteoporosis"   = file.path(FINNGEN_DIR, "finngen_R10_M13_OSTEOPOROSIS.gz"),
  "Fracture_femur" = file.path(FINNGEN_DIR, "finngen_R10_ST19_FRACT_FEMUR.gz")
)
CIS_WINDOW   <- 1e6
P_THRESH     <- 5e-8
P_FALLBACK   <- 5e-6
PRUNE_KB     <- 500

cat("=== deCODE cis-pQTL → Fracture / Falls (FinnGen R10 local) ===\n")
cat("Outcome GWASs:", paste(names(OUTCOME_FILES), collapse = ", "), "\n")
cat("Output:", OUT_DIR, "\n\n")

# ── 1. Load protein lists ─────────────────────────────────────────────────
sema_genes   <- fread(SEMA_FILE)$Gene
triple_genes <- fread(TRIPLE_FILE)$gene
quad_genes   <- fread(QUAD_FILE)$gene
all_genes    <- unique(c(sema_genes, triple_genes, quad_genes))
cat("Total unique proteins:", length(all_genes), "\n\n")

# ── 2. Load gene positions (GRCh38) ──────────────────────────────────────
gene_pos <- fread(GENE_POS_FILE, header = FALSE,
                  col.names = c("chr", "tss", "start", "end", "gene"))
gene_pos[, chr := as.character(chr)]

# ── 3. Build deCODE file → gene mapping ──────────────────────────────────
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

run_genes <- intersect(all_genes, decode_map$decode_gene)
run_genes <- intersect(run_genes, gene_pos$gene)
run_genes <- sort(run_genes)
cat("Proteins with deCODE file + gene position:", length(run_genes), "\n")

missing <- setdiff(all_genes, run_genes)
if (length(missing) > 0) {
  cat("Skipped (no deCODE data):", paste(missing, collapse = ", "), "\n")
}
cat("\n")

# ── 4. Distance-based pruning ────────────────────────────────────────────
prune_distance <- function(dt, window_bp = PRUNE_KB * 1000) {
  if (nrow(dt) <= 1) return(dt)
  dt <- dt[order(Pval)]
  keep <- rep(FALSE, nrow(dt))
  keep[1] <- TRUE
  for (i in 2:nrow(dt)) {
    same_chr <- which(keep & dt$chr_clean == dt$chr_clean[i])
    if (length(same_chr) == 0 ||
        all(abs(dt$Pos[i] - dt$Pos[same_chr]) > window_bp)) {
      keep[i] <- TRUE
    }
  }
  dt[keep]
}

# ── 5. Extract cis instruments for all proteins ──────────────────────────
cat("Extracting deCODE cis instruments for", length(run_genes), "proteins...\n")

ALL_EXP <- list()
SKIP_LOG <- list()

for (i in seq_along(run_genes)) {
  g <- run_genes[i]

  gp <- gene_pos[gene == g]
  if (nrow(gp) > 1) gp <- gp[1]
  gene_chr <- paste0("chr", gp$chr)
  gene_tss <- gp$tss
  cis_start <- max(1, gene_tss - CIS_WINDOW)
  cis_end <- gene_tss + CIS_WINDOW

  dfile <- decode_map[decode_gene == g, file]
  if (length(dfile) > 1) dfile <- dfile[1]
  full_path <- file.path(DECODE_DIR, dfile)

  cmd <- sprintf(
    "zcat '%s' | awk -F'\\t' 'NR==1 || ($1==\"%s\" && $2+0 >= %d && $2+0 <= %d)'",
    full_path, gene_chr, cis_start, cis_end
  )
  cis_raw <- tryCatch(fread(cmd = cmd), error = function(e) NULL)
  if (is.null(cis_raw) || nrow(cis_raw) == 0) {
    SKIP_LOG[[length(SKIP_LOG) + 1]] <- data.table(gene = g, reason = "no_cis_snps")
    next
  }

  cis_sig <- cis_raw[Pval < P_THRESH]
  if (nrow(cis_sig) == 0) {
    cis_sig <- cis_raw[Pval < P_FALLBACK]
  }
  if (nrow(cis_sig) == 0) {
    SKIP_LOG[[length(SKIP_LOG) + 1]] <- data.table(gene = g, reason = "no_sig_cis")
    next
  }

  cis_sig <- cis_sig[!is.na(rsids) & rsids != "" & grepl("^rs", rsids)]
  if (nrow(cis_sig) == 0) {
    SKIP_LOG[[length(SKIP_LOG) + 1]] <- data.table(gene = g, reason = "no_rsids")
    next
  }

  chr_num <- sub("chr", "", cis_sig$Chrom)
  cis_sig[, chr_clean := chr_num]
  cis_sig[, Pos := as.numeric(Pos)]

  pruned <- prune_distance(cis_sig)

  pruned <- pruned[!is.na(Beta) & !is.na(SE) & !is.na(rsids) &
                   Beta != "" & SE != "" & rsids != ""]
  if (nrow(pruned) == 0) {
    SKIP_LOG[[length(SKIP_LOG) + 1]] <- data.table(gene = g, reason = "no_valid_after_prune")
    next
  }

  exp_dat <- tryCatch(data.frame(
    SNP = pruned$rsids,
    beta.exposure = as.numeric(pruned$Beta),
    se.exposure   = as.numeric(pruned$SE),
    pval.exposure = as.numeric(pruned$Pval),
    effect_allele.exposure = pruned$effectAllele,
    other_allele.exposure  = pruned$otherAllele,
    eaf.exposure  = as.numeric(pruned$ImpMAF),
    exposure      = g,
    id.exposure   = paste0(g, "_deCODE"),
    stringsAsFactors = FALSE
  ), error = function(e) {
    cat("  [WARN]", g, "- data.frame construction failed:", conditionMessage(e), "\n")
    NULL
  })
  if (is.null(exp_dat) || nrow(exp_dat) == 0) {
    SKIP_LOG[[length(SKIP_LOG) + 1]] <- data.table(gene = g, reason = "df_construction_failed")
    next
  }

  ALL_EXP[[length(ALL_EXP) + 1]] <- exp_dat

  if (i %% 20 == 0) cat(sprintf("  [%d/%d] %s — %d instruments\n", i, length(run_genes), g, nrow(pruned)))
}

if (length(ALL_EXP) == 0) stop("No instruments extracted for any protein.")

all_exp <- do.call(rbind, ALL_EXP)
all_rsids <- unique(all_exp$SNP)
cat("\nTotal instruments:", nrow(all_exp), "across", length(ALL_EXP), "proteins\n")
cat("Unique rsIDs:", length(all_rsids), "\n\n")

# ── 6. Extract outcome data from local FinnGen R10 files ─────────────────
cat("Extracting outcome data from local FinnGen R10 files for",
    length(all_rsids), "SNPs...\n")

rsid_tmpfile <- tempfile(fileext = ".txt")
writeLines(all_rsids, rsid_tmpfile)

outcome_list <- list()

for (olabel in names(OUTCOME_FILES)) {
  ofile <- OUTCOME_FILES[[olabel]]
  if (!file.exists(ofile)) {
    cat("  [WARN] File not found:", ofile, "— skipping", olabel, "\n")
    next
  }
  cat("  Reading", olabel, "...")

  grep_cmd <- sprintf(
    "zcat '%s' | awk -F'\\t' 'BEGIN{while((getline line < \"%s\")>0) a[line]=1} NR==1{sub(/^#/,\"\"); print; next} ($5 in a)' ",
    ofile, rsid_tmpfile
  )
  fg_sub <- tryCatch(fread(cmd = grep_cmd), error = function(e) NULL)

  if (is.null(fg_sub) || nrow(fg_sub) == 0) {
    cat(" 0 matched\n")
    next
  }
  cat(" matched", nrow(fg_sub), "of", length(all_rsids), "SNPs\n")

  out_df <- data.frame(
    SNP                    = fg_sub$rsids,
    beta.outcome           = fg_sub$beta,
    se.outcome             = fg_sub$sebeta,
    pval.outcome           = fg_sub$pval,
    effect_allele.outcome  = fg_sub$alt,
    other_allele.outcome   = fg_sub$ref,
    eaf.outcome            = fg_sub$af_alt,
    outcome                = olabel,
    id.outcome             = olabel,
    stringsAsFactors       = FALSE
  )
  outcome_list[[length(outcome_list) + 1]] <- out_df
}

unlink(rsid_tmpfile)
if (length(outcome_list) == 0) stop("No outcome data extracted from FinnGen files.")
outcome_dat <- do.call(rbind, outcome_list)

for (olbl in names(OUTCOME_FILES)) {
  n <- sum(outcome_dat$id.outcome == olbl, na.rm = TRUE)
  cat("  ", olbl, ":", n, "SNPs\n")
}
cat("\n")

# ── 7. Run MR per protein x outcome ─────────────────────────────────────
cat("Running MR...\n")
cat(strrep("=", 70), "\n")

MR_ALL   <- list()
INST_ALL <- list()

proteins_in_exp <- unique(all_exp$exposure)
outcome_ids_present <- unique(outcome_dat$id.outcome)

for (oid in outcome_ids_present) {
  oid_label <- oid
  cat("\n--- Outcome:", oid_label, "---\n")

  out_this <- outcome_dat[outcome_dat$id.outcome == oid, , drop = FALSE]

  for (g in proteins_in_exp) {
    exp_g <- all_exp[all_exp$exposure == g, ]
    out_g <- out_this[out_this$SNP %in% exp_g$SNP, , drop = FALSE]
    if (nrow(out_g) == 0) next

    har <- tryCatch(
      suppressMessages(harmonise_data(exp_g, out_g, action = 2)),
      error = function(e) NULL
    )
    if (is.null(har) || sum(har$mr_keep) == 0) next
    har <- har[har$mr_keep, ]

    inst_info <- har[, c("SNP", "beta.exposure", "se.exposure", "pval.exposure",
                          "beta.outcome", "se.outcome", "pval.outcome",
                          "effect_allele.exposure", "other_allele.exposure", "eaf.exposure")]
    inst_info$gene <- g
    inst_info$outcome <- oid_label
    inst_info$outcome_id <- oid
    inst_info$F_stat <- (inst_info$beta.exposure / inst_info$se.exposure)^2
    INST_ALL[[length(INST_ALL) + 1]] <- inst_info

    res <- tryCatch(suppressMessages(mr(har)), error = function(e) NULL)
    if (is.null(res) || nrow(res) == 0) next

    res$gene <- g
    res$outcome_label <- oid_label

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

    res$is_sema_aggravated   <- g %in% sema_genes
    res$is_triple_concordant <- g %in% triple_genes
    res$is_quad_concordant   <- g %in% quad_genes

    MR_ALL[[length(MR_ALL) + 1]] <- res
  }
}

# ── 8. Save ──────────────────────────────────────────────────────────────
cat(strrep("=", 70), "\n")

if (length(MR_ALL) > 0) {
  mr_dt   <- rbindlist(MR_ALL, fill = TRUE)
  inst_dt <- rbindlist(INST_ALL, fill = TRUE)

  mr_dt[, mr_fdr  := p.adjust(pval, method = "BH"),        by = .(method, outcome_label)]
  mr_dt[, mr_bonf := p.adjust(pval, method = "bonferroni"), by = .(method, outcome_label)]

  primary <- mr_dt[method %in% c("Wald ratio", "Inverse variance weighted")]

  fwrite(mr_dt,   file.path(OUT_DIR, "mr_decode_fracfall_all_methods.csv"))
  fwrite(primary, file.path(OUT_DIR, "mr_decode_fracfall_primary.csv"))
  fwrite(inst_dt, file.path(OUT_DIR, "mr_decode_fracfall_instruments.csv"))

  if (length(SKIP_LOG) > 0) {
    fwrite(rbindlist(SKIP_LOG), file.path(OUT_DIR, "mr_decode_fracfall_skipped.csv"))
  }

  for (olbl in unique(primary$outcome_label)) {
    p_sub <- primary[outcome_label == olbl]
    cat("\n=== RESULTS SUMMARY:", olbl, "===\n")
    cat("Proteins tested:", uniqueN(p_sub$gene), "\n")
    cat("Nominal P < 0.05:", sum(p_sub$pval < 0.05), "\n")
    cat("FDR < 0.05:", sum(p_sub$mr_fdr < 0.05, na.rm = TRUE), "\n")
    cat("Bonferroni < 0.05:", sum(p_sub$mr_bonf < 0.05, na.rm = TRUE), "\n")

    sig <- p_sub[pval < 0.05][order(pval)]
    if (nrow(sig) > 0) {
      cat("\nNominal hits:\n")
      for (j in seq_len(nrow(sig))) {
        tags <- c()
        if (sig$is_quad_concordant[j]) tags <- c(tags, "QUAD")
        if (sig$is_triple_concordant[j]) tags <- c(tags, "TRIPLE")
        if (sig$is_sema_aggravated[j]) tags <- c(tags, "SEMA")
        cat(sprintf("  %s: b=%.4f, P=%.2e, method=%s, nsnp=%d [%s]\n",
                    sig$gene[j], sig$b[j], sig$pval[j], sig$method[j],
                    sig$nsnp[j], paste(tags, collapse = " ")))
      }
    }
  }

  cat("\nInstrument F-statistics (pooled):\n")
  cat("  Mean:", round(mean(inst_dt$F_stat, na.rm = TRUE), 1), "\n")
  cat("  Median:", round(median(inst_dt$F_stat, na.rm = TRUE), 1), "\n")
  cat("  F < 10:", sum(inst_dt$F_stat < 10, na.rm = TRUE), "/", nrow(inst_dt), "\n")
  cat("  Multi-SNP proteins:", sum(table(inst_dt$gene) >= 2), "\n")
} else {
  cat("\nNo MR results produced.\n")
}

cat("\nOutput:", OUT_DIR, "\n")
cat("=== Done ===\n")
