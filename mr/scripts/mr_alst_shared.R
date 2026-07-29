## Shared MR helpers: BMI-adjusted pQTL ↔ BMI-adjusted ALST (TwoSampleMR).


# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
})

OUT_BASE <- file.path(RESULTS_DIR, "mr_protein_to_alst")

PROTEINS <- data.table(
  gene     = c("ACAN",  "FGF21", "GDF15", "GHR",   "IGFBP2", "IGFBP3", "LEP"),
  exposure = c("protein_x.12", "protein_x.1039", "protein_x.1137",
               "protein_x.1156", "protein_x.1344", "protein_x.1345",
               "protein_x.1572")
)

CIS_GENES <- data.table(
  gene = c("ACAN",  "FGF21", "GDF15", "GHR",   "IGFBP2", "IGFBP3", "LEP"),
  chr  = c(15,       19,      19,       5,        2,        7,        7),
  tss  = c(89346171, 49269000, 18478891, 42423625, 217497595, 45927498, 127881331)
)

CIS_WINDOW <- 1e6
P_THRESH   <- 5e-8
P_FALLBACK <- 5e-6
CLUMP_R2   <- 0.001
CLUMP_KB   <- 10000

check_opengwas_jwt <- function() {
  if (!nzchar(Sys.getenv("OPENGWAS_JWT", ""))) {
    stop("OPENGWAS_JWT is not set. Register at https://api.opengwas.io/ and export ",
         "OPENGWAS_JWT before running.")
  }
}

read_regenie <- function(pheno_name, stratum = "full",
                         min_log10p = NULL, snp_ids = NULL,
                         chr = NULL) {
  s2_dir <- file.path(REGENIE_SCRATCH, pheno_name, stratum, "step2")
  files <- list.files(s2_dir, pattern = paste0("_", pheno_name, "\\.regenie(\\.gz)?$"),
                      full.names = TRUE)
  if (length(files) == 0) stop("No step2 files for ", pheno_name)

  if (!is.null(chr)) {
    chr_pat <- paste0("_chr", chr, "_")
    files <- files[grepl(chr_pat, files)]
    if (length(files) == 0) stop("No step2 file for ", pheno_name, " chr", chr)
  }

  COL_NAMES <- c("CHROM","GENPOS","ID","ALLELE0","ALLELE1",
                  "A1FREQ","N","TEST","BETA","SE","CHISQ","LOG10P","EXTRA")

  read_one <- function(f) {
    if (!is.null(min_log10p)) {
      cmd <- sprintf(
        "awk 'NR==1 || $12+0 >= %.6f' '%s'", min_log10p, f)
      return(fread(cmd = cmd, header = TRUE))
    }
    if (!is.null(snp_ids)) {
      snp_tmp <- tempfile(fileext = ".txt")
      writeLines(snp_ids, snp_tmp)
      cmd <- sprintf(
        "awk 'FNR==NR{a[$1];next} FNR==1 || ($3 in a)' '%s' '%s'",
        snp_tmp, f)
      dt <- fread(cmd = cmd, header = TRUE)
      unlink(snp_tmp)
      return(dt)
    }
    fread(f)
  }

  cat("  Reading", length(files), "chr files for", pheno_name)
  if (!is.null(min_log10p)) cat(" (LOG10P >=", round(min_log10p, 2), ")")
  if (!is.null(snp_ids))    cat(" (", length(snp_ids), " SNP filter)")
  if (!is.null(chr))        cat(" (chr", chr, "only)")
  cat("\n")

  dt <- rbindlist(lapply(files, read_one), use.names = TRUE)
  setnames(dt, COL_NAMES)
  dt[, P := 10^(-LOG10P)]
  dt
}

format_exp <- function(ss, label, id_label, add_chr = FALSE) {
  df <- data.frame(
    SNP = ss$ID, beta.exposure = ss$BETA, se.exposure = ss$SE,
    pval.exposure = ss$P, effect_allele.exposure = ss$ALLELE1,
    other_allele.exposure = ss$ALLELE0, eaf.exposure = ss$A1FREQ,
    exposure = label, id.exposure = id_label,
    samplesize.exposure = ss$N, stringsAsFactors = FALSE
  )
  if (add_chr && "CHROM" %in% names(ss)) df$chr.exposure <- ss$CHROM
  df
}

format_out <- function(ss, label, id_label) {
  data.frame(
    SNP = ss$ID, beta.outcome = ss$BETA, se.outcome = ss$SE,
    pval.outcome = ss$P, effect_allele.outcome = ss$ALLELE1,
    other_allele.outcome = ss$ALLELE0, eaf.outcome = ss$A1FREQ,
    outcome = label, id.outcome = id_label,
    samplesize.outcome = ss$N, stringsAsFactors = FALSE
  )
}

openid_clump <- function(dat, label = "clump") {
  if (nrow(dat) <= 1L) return(dat)
  cd <- tryCatch({
    suppressMessages(
      TwoSampleMR::clump_data(
        dat,
        clump_kb = CLUMP_KB,
        clump_r2 = CLUMP_R2,
        clump_p1 = 1,
        clump_p2 = 1
      ))
  }, error = function(e) {
    cat("    OpenGWAS clump error (", label, "): ", e$message, "\n", sep = "")
    NULL
  })
  if (!is.null(cd) && nrow(cd) > 0) return(cd)

  cat("    Clumping failed or empty — using strongest-p SNP\n")
  dat[which.min(dat$pval.exposure), , drop = FALSE]
}

#' Build cis ALST (~lead ± CIS_WINDOW) clumped exposures for reverse MR.
build_alst_cis_reverse_instruments <- function(alst, label_suffix = "") {
  alst_for_lead <- alst[!is.na(P)]
  if (nrow(alst_for_lead) == 0) stop("ALST summary has no valid P values")
  lead_alst <- alst_for_lead[which.min(P)]
  cat("  ALST cis anchor (lead GWAS SNP):", lead_alst$ID, " chr", lead_alst$CHROM,
      " GENPOS=", lead_alst$GENPOS, "\n", sep = "")
  alst_cis <- alst[CHROM == lead_alst$CHROM &
                     GENPOS >= (lead_alst$GENPOS - CIS_WINDOW) &
                     GENPOS <= (lead_alst$GENPOS + CIS_WINDOW)]
  cat("    SNPs in cis window (±", format(CIS_WINDOW / 1e6, digits = 2), " Mb): ",
      format(nrow(alst_cis), big.mark = ","), "\n", sep = "")
  alst_sig <- alst_cis[P < P_THRESH]
  thresh_rev <- P_THRESH
  if (nrow(alst_sig) == 0) {
    cat("    No cis p<5e-8 for ALST — relaxing to p<5e-6\n")
    alst_sig <- alst_cis[P < P_FALLBACK]
    thresh_rev <- P_FALLBACK
  }
  cat("  ALST cis significant (reverse instruments, p<", thresh_rev, "): ",
      nrow(alst_sig), "\n", sep = "")
  if (nrow(alst_sig) == 0) return(NULL)
  alst_exp_all <- format_exp(alst_sig, "ALST_BMIadj", "ALST_BMIadj", add_chr = TRUE)
  cat("  Clumping ALST cis instruments (OpenGWAS", label_suffix, ")...\n", sep = "")
  out <- openid_clump(alst_exp_all, paste0("ALST_reverse_cis_", label_suffix))
  cat("  ALST cis instruments after clump:", nrow(out), "\n")
  out
}

run_mr_suite <- function(har, gene, instrument_set, direction = "forward") {
  har <- har[har$mr_keep, ]
  if (nrow(har) == 0) return(list(mr = NULL, het = NULL, plt = NULL, steiger = NULL, inst = NULL))

  inst <- har[, c("SNP","beta.exposure","se.exposure","pval.exposure",
                   "beta.outcome","se.outcome","pval.outcome",
                   "effect_allele.exposure","other_allele.exposure","eaf.exposure")]
  inst$gene <- gene
  inst$instrument_set <- instrument_set
  inst$direction <- direction
  inst$F_stat <- (inst$beta.exposure / inst$se.exposure)^2

  res <- tryCatch(mr(har), error = function(e) {
    cat("    MR error:", e$message, "\n"); NULL
  })
  if (!is.null(res)) {
    res$gene <- gene
    res$instrument_set <- instrument_set
    res$direction <- direction
  }

  het <- NULL; plt <- NULL
  if (nrow(har) >= 2) {
    het <- tryCatch(mr_heterogeneity(har), error = function(e) NULL)
    plt <- tryCatch(mr_pleiotropy_test(har), error = function(e) NULL)
    if (!is.null(het)) { het$gene <- gene; het$instrument_set <- instrument_set; het$direction <- direction }
    if (!is.null(plt)) { plt$gene <- gene; plt$instrument_set <- instrument_set; plt$direction <- direction }
  }

  stg <- tryCatch(directionality_test(har), error = function(e) NULL)
  if (!is.null(stg)) { stg$gene <- gene; stg$instrument_set <- instrument_set; stg$direction <- direction }

  list(mr = res, het = het, plt = plt, steiger = stg, inst = inst)
}

save_mr_csvs <- function(MR_ALL, HET_ALL, PLT_ALL, STG_ALL, INST_ALL,
                        out_dir, basename_prefix,
                        ivw_fname = paste0(basename_prefix, "_IVW_summary.csv"),
                        summary_rds = paste0(basename_prefix, "_results.rds")) {
  save_dt <- function(lst, fname) {
    fp <- file.path(out_dir, fname)
    if (length(lst) > 0) {
      dt <- rbindlist(lst, fill = TRUE)
      fwrite(dt, fp)
      cat("  ", fname, " (", nrow(dt), " rows)\n", sep = "")
      return(dt)
    }
    cat("  ", fname, ": empty\n", sep = "")
    NULL
  }
  cat("\n=== Saving:", basename_prefix, "===\n")
  mr_dt   <- save_dt(MR_ALL,   paste0(basename_prefix, "_all_methods.csv"))
  save_dt(HET_ALL, paste0(basename_prefix, "_heterogeneity.csv"))
  save_dt(PLT_ALL, paste0(basename_prefix, "_pleiotropy.csv"))
  save_dt(STG_ALL, paste0(basename_prefix, "_steiger.csv"))
  inst_dt <- save_dt(INST_ALL, paste0(basename_prefix, "_instruments.csv"))
  if (!is.null(mr_dt)) {
    saveRDS(mr_dt, file.path(out_dir, summary_rds))
    ivw <- mr_dt[method == "Inverse variance weighted"]
    fwrite(ivw, file.path(out_dir, ivw_fname))
    cat("\n  === IVW (Inverse variance weighted only) ===\n")
    if (nrow(ivw)) print(ivw)
  }
  if (!is.null(inst_dt) && nrow(inst_dt)) {
    cat("\n  === F-stats / instruments ===\n")
    cols <- intersect(c("gene","instrument_set","direction","SNP","F_stat"), names(inst_dt))
    print(unique(inst_dt[, ..cols]))
  }
  invisible(list(mr = mr_dt, inst = inst_dt))
}
