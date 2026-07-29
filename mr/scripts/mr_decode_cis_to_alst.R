#!/usr/bin/env Rscript
# Proteome-wide cis-MR: deCODE SomaScan pQTLs → BMI-adjusted ALST GWAS.
#
# Exposure: deCODE Iceland pQTLs (Ferkingstad et al. Nat Genet 2021; SomaScan; N≈35K).
#           Unadjusted for BMI.  Genome build: GRCh38.
# Outcome:  In-house BMI-adjusted ALST REGENIE GWAS (UKB hallmarks held-out; GRCh37).
#
# Matching is on rsID (build-independent); cis defined as ±1Mb of GRCh38 TSS.
# Distance-based pruning (500kb windows, keep strongest per window) avoids
# OpenGWAS API dependency and is appropriate for cis instruments.
#
# This is a TRUE two-sample MR: exposure (Iceland) and outcome (UKB) are
# from non-overlapping cohorts on different platforms (SomaScan vs Olink).



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
})

ALST_PWAS_CSV   <- file.path(RESULTS_DIR, "ALST_PWAS_all_proteins_adj_BMI_GlycStatus.csv")
GENE_POS_FILE   <- GENCODE_GENES
OUT_DIR         <- file.path(RESULTS_DIR, "mr_decode_cis_to_alst")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

CIS_WINDOW <- 1e6
P_THRESH   <- 5e-8
P_FALLBACK <- 5e-6
PRUNE_KB   <- 500
RESTRICT_TO_BONF <- Sys.getenv("MR_RESTRICT_BONF", "1") == "1"

# Chunking for SLURM array parallelism
args <- commandArgs(trailingOnly = TRUE)
CHUNK_ID  <- if (length(args) >= 1) as.integer(args[1]) else 1L
N_CHUNKS  <- if (length(args) >= 2) as.integer(args[2]) else 1L
if (is.na(CHUNK_ID) || is.na(N_CHUNKS)) { CHUNK_ID <- 1L; N_CHUNKS <- 1L }

cat("=== Proteome-wide cis-MR: deCODE (Iceland) → ALST (BMI-adj, UKB) ===\n")
cat("Chunk:", CHUNK_ID, "/", N_CHUNKS, "\n")
cat("Restrict to ALST Bonferroni proteins:", RESTRICT_TO_BONF, "\n")
cat("Cis window:", CIS_WINDOW / 1e6, "Mb | P threshold:", P_THRESH, "\n")
cat("Output:", OUT_DIR, "\n\n")

# ─── Load gene positions (GRCh38) ───
gene_pos <- fread(GENE_POS_FILE, header = FALSE,
                  col.names = c("chr", "tss", "start", "end", "gene"))
gene_pos[, chr := as.character(chr)]
cat("Gene position reference: ", nrow(gene_pos), " protein-coding genes (GRCh38)\n")

# ─── Build deCODE file → gene mapping ───
decode_files <- list.files(DECODE_DIR, pattern = "\\.txt\\.gz$", full.names = FALSE)
cat("deCODE files found:", length(decode_files), "\n")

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
cat("deCODE files with gene mapping:", nrow(decode_map), "\n")
cat("Unique deCODE genes:", uniqueN(decode_map$decode_gene), "\n")

# ─── Load ALST PWAS to get target protein list ───
coding143 <- fread(CODING143, sep = "\t", quote = "")
coding143[, gene := sub(";.*", "", meaning)]
coding143[, olink_idx := as.character(coding)]

alst_pwas <- fread(ALST_PWAS_CSV)
alst_prot <- alst_pwas[grepl("scale\\(protein_x", term)]
alst_prot[, olink_idx := sub("^protein_x\\.", "", Exposure)]
alst_prot <- merge(alst_prot, coding143[, .(olink_idx, gene)], by = "olink_idx", all.x = TRUE)
alst_prot[is.na(gene) | gene == "", code := paste0("idx.", olink_idx)]
alst_prot[!is.na(gene) & gene != "", code := gene]
alst_prot[, Bonf := p.adjust(p.value, method = "bonferroni")]
alst_prot[, FDR := p.adjust(p.value, method = "BH")]

if (RESTRICT_TO_BONF) {
  target_genes <- alst_prot[Bonf < 0.05, unique(code)]
  cat("ALST Bonferroni proteins:", length(target_genes), "\n")
} else {
  target_genes <- unique(alst_prot$code)
  cat("All ALST PWAS proteins:", length(target_genes), "\n")
}

# ─── Intersect: target genes × deCODE availability × gene position ref ───
run_genes <- intersect(target_genes, decode_map$decode_gene)
run_genes <- intersect(run_genes, gene_pos$gene)
cat("Proteins with deCODE file + gene position:", length(run_genes), "\n")

# Apply chunking
run_genes <- sort(run_genes)
chunk_idx <- which((seq_along(run_genes) - 1) %% N_CHUNKS + 1 == CHUNK_ID)
run_genes <- run_genes[chunk_idx]
cat("This chunk:", length(run_genes), "proteins\n\n")

# ─── Distance-based pruning (avoid API) ───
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

# ─── Pre-load ALL ALST GWAS rsIDs for fast lookup ───
# (read all chr files once; we'll subset per protein later)
cat("Pre-loading ALST outcome GWAS (all chromosomes)...\n")
s2_dir <- file.path(REGENIE_SCRATCH, "ALST", "full", "step2")
s2_files <- list.files(s2_dir, pattern = "_ALST\\.regenie(\\.gz)?$", full.names = TRUE)
cat("  ALST step2 files:", length(s2_files), "\n")

COL_NAMES <- c("CHROM","GENPOS","ID","ALLELE0","ALLELE1","A1FREQ","N",
               "TEST","BETA","SE","CHISQ","LOG10P","EXTRA")

read_alst_chr <- function(f) {
  dt <- fread(f)
  setnames(dt, COL_NAMES)
  dt[, P := 10^(-LOG10P)]
  dt
}

alst_all <- rbindlist(lapply(s2_files, read_alst_chr), use.names = TRUE)
setkey(alst_all, ID)
cat("  ALST total SNPs:", format(nrow(alst_all), big.mark = ","), "\n")
cat("  Unique rsIDs:", format(uniqueN(alst_all$ID), big.mark = ","), "\n\n")

# ─── Run MR per protein ───
cat("Running MR for", length(run_genes), "proteins...\n")
cat(strrep("=", 70), "\n")

MR_ALL   <- list()
INST_ALL <- list()
SKIP_LOG <- list()
t0 <- proc.time()[3]

for (i in seq_along(run_genes)) {
  g <- run_genes[i]

  # Gene position (GRCh38)
  gp <- gene_pos[gene == g]
  if (nrow(gp) > 1) gp <- gp[1]  # take first if duplicates
  gene_chr <- paste0("chr", gp$chr)
  gene_tss <- gp$tss

  # deCODE file
  dfile <- decode_map[decode_gene == g, file]
  if (length(dfile) > 1) dfile <- dfile[1]
  full_path <- file.path(DECODE_DIR, dfile)

  # Read cis region from deCODE (GRCh38 coords)
  cis_start <- max(1, gene_tss - CIS_WINDOW)
  cis_end <- gene_tss + CIS_WINDOW

  cmd <- sprintf(
    "zcat '%s' | awk -F'\\t' 'NR==1 || ($1==\"%s\" && $2+0 >= %d && $2+0 <= %d)'",
    full_path, gene_chr, cis_start, cis_end
  )
  cis_raw <- tryCatch(fread(cmd = cmd), error = function(e) NULL)
  if (is.null(cis_raw) || nrow(cis_raw) == 0) {
    SKIP_LOG[[length(SKIP_LOG) + 1]] <- data.table(gene = g, reason = "no_cis_snps")
    next
  }

  # Filter to genome-wide significant
  cis_sig <- cis_raw[Pval < P_THRESH]
  thresh_used <- P_THRESH
  if (nrow(cis_sig) == 0) {
    cis_sig <- cis_raw[Pval < P_FALLBACK]
    thresh_used <- P_FALLBACK
  }
  if (nrow(cis_sig) == 0) {
    SKIP_LOG[[length(SKIP_LOG) + 1]] <- data.table(gene = g, reason = "no_sig_cis")
    next
  }

  # Require valid rsIDs
  cis_sig <- cis_sig[grepl("^rs[0-9]", rsids)]
  if (nrow(cis_sig) == 0) {
    SKIP_LOG[[length(SKIP_LOG) + 1]] <- data.table(gene = g, reason = "no_rsid")
    next
  }

  # Distance-based pruning
  cis_sig[, chr_clean := sub("^chr", "", Chrom)]
  cis_pruned <- prune_distance(cis_sig)

  # Format as TwoSampleMR exposure
  exp_dat <- data.frame(
    SNP = cis_pruned$rsids,
    beta.exposure = cis_pruned$Beta,
    se.exposure = cis_pruned$SE,
    pval.exposure = cis_pruned$Pval,
    effect_allele.exposure = cis_pruned$effectAllele,
    other_allele.exposure = cis_pruned$otherAllele,
    eaf.exposure = cis_pruned$ImpMAF,
    exposure = paste0(g, "_deCODE"),
    id.exposure = paste0(g, "_deCODE"),
    samplesize.exposure = cis_pruned$N,
    stringsAsFactors = FALSE
  )

  # Match to ALST outcome (by rsID)
  out_match <- alst_all[ID %in% cis_pruned$rsids]
  if (nrow(out_match) == 0) {
    SKIP_LOG[[length(SKIP_LOG) + 1]] <- data.table(gene = g, reason = "no_alst_match")
    next
  }

  out_dat <- data.frame(
    SNP = out_match$ID,
    beta.outcome = out_match$BETA,
    se.outcome = out_match$SE,
    pval.outcome = out_match$P,
    effect_allele.outcome = out_match$ALLELE1,
    other_allele.outcome = out_match$ALLELE0,
    eaf.outcome = out_match$A1FREQ,
    outcome = "ALST_BMIadj",
    id.outcome = "ALST_BMIadj",
    samplesize.outcome = out_match$N,
    stringsAsFactors = FALSE
  )

  # Harmonise
  har <- tryCatch(
    harmonise_data(exp_dat, out_dat, action = 2),
    error = function(e) NULL
  )
  if (is.null(har) || sum(har$mr_keep) == 0) {
    SKIP_LOG[[length(SKIP_LOG) + 1]] <- data.table(gene = g, reason = "harmonise_fail")
    next
  }
  har <- har[har$mr_keep, ]

  # Instrument-level info
  inst_info <- har[, c("SNP","beta.exposure","se.exposure","pval.exposure",
                        "beta.outcome","se.outcome","pval.outcome",
                        "effect_allele.exposure","other_allele.exposure","eaf.exposure")]
  inst_info$gene <- g
  inst_info$F_stat <- (inst_info$beta.exposure / inst_info$se.exposure)^2
  inst_info$p_thresh_used <- thresh_used
  inst_info$n_cis_raw <- nrow(cis_raw)
  inst_info$n_cis_sig <- nrow(cis_sig)
  inst_info$n_pruned <- nrow(cis_pruned)
  INST_ALL[[length(INST_ALL) + 1]] <- inst_info

  # Run MR
  res <- tryCatch(mr(har), error = function(e) NULL)
  if (is.null(res) || nrow(res) == 0) next

  res$gene <- g

  # Sensitivity for multi-SNP
  if (nrow(har) >= 2) {
    het <- tryCatch(mr_heterogeneity(har), error = function(e) NULL)
    plt <- tryCatch(mr_pleiotropy_test(har), error = function(e) NULL)
    if (!is.null(het)) { res$Q <- het$Q[1]; res$Q_pval <- het$Q_pval[1] }
    if (!is.null(plt)) res$egger_intercept_pval <- plt$pval[1]
  }

  # Steiger directionality
  stg <- tryCatch(directionality_test(har), error = function(e) NULL)
  if (!is.null(stg)) {
    res$steiger_correct_direction <- stg$correct_causal_direction[1]
    res$steiger_pval <- stg$steiger_pval[1]
  }

  # ALST PWAS info for triangulation
  pwas_row <- alst_prot[code == g]
  if (nrow(pwas_row) > 0) {
    res$alst_pwas_beta <- pwas_row$estimate[1]
    res$alst_pwas_pval <- pwas_row$p.value[1]
    res$alst_pwas_bonf <- pwas_row$Bonf[1]
    res$alst_pwas_fdr <- pwas_row$FDR[1]
  }

  MR_ALL[[length(MR_ALL) + 1]] <- res

  if (i %% 100 == 0 || i == length(run_genes)) {
    elapsed <- proc.time()[3] - t0
    cat(sprintf("  [%d/%d] %s  elapsed=%.0fs  MR_hits=%d\n",
                i, length(run_genes), g, elapsed, length(MR_ALL)))
  }
}

cat(strrep("=", 70), "\n")

# ─── Save results ───
chunk_suffix <- if (N_CHUNKS > 1) sprintf("_chunk%03d", CHUNK_ID) else ""

if (length(SKIP_LOG) > 0) {
  skip_dt <- rbindlist(SKIP_LOG, fill = TRUE)
  fwrite(skip_dt, file.path(OUT_DIR, paste0("mr_decode_cis_alst_skipped", chunk_suffix, ".csv")))
  cat("\nSkipped proteins:", nrow(skip_dt), "\n")
  cat("  Reasons:\n")
  print(skip_dt[, .N, by = reason][order(-N)])
}

if (length(MR_ALL) > 0) {
  mr_dt <- rbindlist(MR_ALL, fill = TRUE)
  inst_dt <- rbindlist(INST_ALL, fill = TRUE)

  # Per-chunk p-adjust is provisional; final correction across all chunks done at merge
  mr_dt[, mr_fdr := p.adjust(pval, method = "BH"), by = method]
  mr_dt[, mr_bonf := p.adjust(pval, method = "bonferroni"), by = method]

  fwrite(mr_dt, file.path(OUT_DIR, paste0("mr_decode_cis_alst_all_methods", chunk_suffix, ".csv")))
  fwrite(inst_dt, file.path(OUT_DIR, paste0("mr_decode_cis_alst_instruments", chunk_suffix, ".csv")))

  wald <- mr_dt[method == "Wald ratio"]
  ivw <- mr_dt[method == "Inverse variance weighted"]
  primary <- rbind(wald, ivw)
  fwrite(primary, file.path(OUT_DIR, paste0("mr_decode_cis_alst_primary", chunk_suffix, ".csv")))

  cat("\nResults:\n")
  cat("  Proteins with MR results:", uniqueN(mr_dt$gene), "\n")
  cat("  Wald ratio results:", nrow(wald), "\n")
  cat("  IVW results:", nrow(ivw), "\n")
  cat("  Primary (Wald + IVW) nominal P < 0.05:", sum(primary$pval < 0.05), "\n")
  cat("  Primary FDR < 0.05:", sum(primary$mr_fdr < 0.05, na.rm = TRUE), "\n")
  cat("  Primary Bonferroni < 0.05:", sum(primary$mr_bonf < 0.05, na.rm = TRUE), "\n")
  cat("\n  Methods breakdown:\n")
  print(mr_dt[, .N, by = method][order(-N)])

  cat("\n  Mean F-stat:", round(mean(inst_dt$F_stat, na.rm = TRUE), 1), "\n")
  cat("  Median F-stat:", round(median(inst_dt$F_stat, na.rm = TRUE), 1), "\n")
  cat("  F < 10:", sum(inst_dt$F_stat < 10, na.rm = TRUE), "/", nrow(inst_dt), "\n")

  if (any(!is.na(mr_dt$steiger_correct_direction))) {
    cat("  Steiger correct direction:",
        sum(mr_dt$steiger_correct_direction == TRUE, na.rm = TRUE), "/",
        sum(!is.na(mr_dt$steiger_correct_direction)), "\n")
  }

  # Multi-SNP proteins
  multi_snp <- inst_dt[, .N, by = gene][N >= 2]
  cat("\n  Proteins with >=2 instruments:", nrow(multi_snp), "\n")
  if (nrow(multi_snp) > 0) {
    cat("  (these have IVW, Weighted Median, MR-Egger in addition to Wald ratio)\n")
  }
} else {
  cat("\nNo MR results produced.\n")
}

cat("\nOutput dir:", OUT_DIR, "\n")
elapsed_total <- proc.time()[3] - t0
cat(sprintf("Total time: %.1f min\n", elapsed_total / 60))
cat("=== Done ===\n")
