#!/usr/bin/env Rscript
# PheWAS-MR v2: Proper two-sample MR safety scan for ITIH3 and HYAL1.
#
# Fixes over v1:
#   1. Explicit allele harmonization between exposure and outcome
#   2. Sample overlap flagging: UKB-PPP instruments only used against non-UKB outcomes
#   3. IVW + MR-Egger + weighted median for multi-instrument sets (ITIH3 deCODE: 3 SNPs)
#   4. Separate analysis tiers: UKB-PPP vs deCODE exposure sources
#   5. Wald ratio with delta-method SE for single-instrument analyses
#
# Exposure sources:
#   UKB-PPP (Sun et al. Nature 2023, ST10): Olink, European, N~54K
#   deCODE (Ferkingstad et al. Nat Genet 2021): SomaScan, Icelandic, N~35K
#
# Outcome sources: IEU OpenGWAS (mixed cohorts via phewas() with pval <= 0.01)



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(ieugwasr)
  library(data.table)
  library(ggplot2)
  library(dplyr)
})

OUT_DIR <- file.path(RESULTS_DIR, "phewas")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ─── Instrument definitions ─────────────────────────────────────────────────
# All allele/beta information from the original MR instrument tables.
# effect_allele is the allele whose effect on the protein is given by beta_exp.
instruments <- list(
  ITIH3 = list(
    gene = "ITIH3",
    ukb_ppp = data.table(
      rsid         = "rs9881468",
      beta_exp     = 0.30474,
      se_exp       = 0.00615462,
      pval_exp     = 0,
      ea_exp       = "T",
      oa_exp       = "C",
      eaf_exp      = 0.334339,
      F_stat       = 2451.64,
      n_exp        = 54219,
      platform     = "Olink",
      population   = "European (UKB)"
    ),
    decode = data.table(
      rsid         = c("rs34017441",  "rs6802320",   "rs191276410"),
      beta_exp     = c(0.4731,         0.3221,        -1.2231),
      se_exp       = c(0.00569,        0.005811,       0.036358),
      pval_exp     = c(0,              0,              4.36e-248),
      ea_exp       = c("C",            "C",            "G"),
      oa_exp       = c("T",            "T",            "C"),
      eaf_exp      = c(0.40434,        0.37347,        0.01163),
      F_stat       = c(6913.24,        3072.41,        1131.68),
      n_exp        = c(35559,          35559,          35559),
      platform     = "SomaScan",
      population   = "Icelandic (deCODE)"
    )
  ),
  HYAL1 = list(
    gene = "HYAL1",
    ukb_ppp = data.table(
      rsid         = "rs116482870",
      beta_exp     = -0.542109,
      se_exp       = 0.0126893,
      pval_exp     = 0,
      ea_exp       = "T",
      oa_exp       = "C",
      eaf_exp      = 0.0617706,
      F_stat       = 1825.15,
      n_exp        = 54219,
      platform     = "Olink",
      population   = "European (UKB)"
    ),
    decode = data.table(
      rsid         = c("rs116482870",  "rs115594777", "rs141260127"),
      beta_exp     = c(-0.2665,        -0.1347,       -0.156),
      se_exp       = c(0.018844,        0.01643,       0.020065),
      pval_exp     = c(2.09e-45,        2.44e-16,      7.57e-15),
      ea_exp       = c("T",             "G",           "T"),
      oa_exp       = c("C",             "A",           "C"),
      eaf_exp      = c(0.04775,         0.0658,        0.04247),
      F_stat       = c(200.01,          67.21,         60.45),
      n_exp        = c(35559,           35559,         35559),
      platform     = "SomaScan",
      population   = "Icelandic (deCODE)"
    )
  ),
  PROC = list(
    gene = "PROC",
    # UKB-PPP cis-pQTL (Sun et al. 2023, ST10): rs1799809 (2:128175875 G>A),
    # effect allele = A. Extracted from 41586_2023_6592_MOESM3_ESM.xlsx (ST10).
    ukb_ppp = data.table(
      rsid         = "rs1799809",
      beta_exp     = 0.192655,
      se_exp       = 0.00577049,
      pval_exp     = 10^(-243.664),
      ea_exp       = "A",
      oa_exp       = "G",
      eaf_exp      = 0.563924,
      F_stat       = (0.192655 / 0.00577049)^2,
      n_exp        = 54219,
      platform     = "Olink",
      population   = "European (UKB)"
    ),
    # deCODE SomaScan cis-pQTL (Ferkingstad et al. 2021): rs6753288,
    # effect allele = A. From mr_decode_cis_to_alst instruments output.
    decode = data.table(
      rsid         = "rs6753288",
      beta_exp     = -0.133,
      se_exp       = 0.007897,
      pval_exp     = 1.21e-63,
      ea_exp       = "A",
      oa_exp       = "G",
      eaf_exp      = 0.42879,
      F_stat       = 283.647529884454,
      n_exp        = 35559,
      platform     = "SomaScan",
      population   = "Icelandic (deCODE)"
    )
  )
)

# UKB outcome batches whose IDs themselves signal UK Biobank provenance.
UKB_BATCHES <- c("ukb-b", "ukb-d", "ukb-a", "ukb-e")

# ─── UK Biobank provenance detection (metadata-based) ───────────────────────
# Prefix matching alone misses UKB-derived GWAS hosted under other batches
# (notably many `ebi-a` GCST studies, e.g. Pei et al. 2020 appendicular lean
# mass = ebi-a-GCST90000025-27). To avoid undetected sample overlap with the
# UKB-PPP exposure tier, we additionally interrogate the OpenGWAS metadata
# (consortium / author / note / sample_size source) for any UK Biobank mention.
UKB_TEXT_REGEX <- "(?i)uk[ -]?biobank|\\bukbb?\\b|neale lab|pan[- ]?ukbb?"

flag_ukb_outcomes <- function(ids) {
  ids <- unique(ids)
  # Always TRUE for the explicit UKB batch prefixes.
  by_prefix <- vapply(ids, function(id)
    any(vapply(UKB_BATCHES, function(b) startsWith(id, b), logical(1))),
    logical(1))

  # Query metadata for the remaining (non-prefix) ids and scan text fields.
  by_meta <- setNames(rep(FALSE, length(ids)), ids)
  to_check <- ids[!by_prefix]
  if (length(to_check) > 0) {
    info <- tryCatch(as.data.table(ieugwasr::gwasinfo(to_check)),
                     error = function(e) {
                       cat("  WARN: gwasinfo() failed (", conditionMessage(e),
                           "); falling back to prefix-only flags\n", sep = "")
                       NULL
                     })
    if (!is.null(info) && nrow(info) > 0) {
      txt_cols <- intersect(c("consortium", "author", "note", "trait", "group_name",
                              "subcategory", "category"), names(info))
      info[, ukb_text := Reduce(`|`, lapply(txt_cols, function(cc)
        grepl(UKB_TEXT_REGEX, get(cc))))]
      hit <- info[ukb_text == TRUE, id]
      by_meta[ids %in% hit] <- TRUE
    }
  }
  res <- by_prefix | by_meta[ids]
  setNames(as.logical(res), ids)
}

# ─── Trait categorisation ────────────────────────────────────────────────────
categorize_trait <- function(trait_name) {
  t <- tolower(trait_name)
  cats <- c(
    "Bone"             = "fracture|osteoporos|bone mineral|bmd|bone density",
    "Joint"            = "osteoarthritis|joint pain|joint disorder|mucopolysaccharidos|arthritis|cartilage|coxarthrosis|gonarthrosis",
    "Vascular"         = "blood pressure|hypertens|atheroscleros|stroke|myocardial infarct|\\bmi\\b|coronary|aneurysm|peripheral arter|isch[ae]emic heart|angina|heart failure|cardiac|aortic|pulse wave|arterial stiff|cerebrovascular|intracranial",
    "Inflammatory"     = "\\bcrp\\b|c-reactive|il-6|interleukin|autoimmun|rheumatoid|lupus|\\bsle\\b|inflammat|psoriasis|crohn|colitis|ibd|asthma|allerg|eczema|atop|ankylosing|ulcerative",
    "Metabolic"        = "\\bt2d\\b|type 2 diabet|\\bbmi\\b|body mass|body composition|lipid|cholesterol|triglyceride|ldl|hdl|glucose|hba1c|glyc|insulin|waist|obesity|adipos|urate|gout",
    "Coagulation"      = "\\bdvt\\b|deep vein|pulmonary emboli|\\bpe\\b|bleed|\\binr\\b|platelet|thromb|fibrinogen|coagul|prothrombin|venous thromboembolism|\\bvte\\b|factor viii|factor v",
    "Renal"            = "\\begfr\\b|\\bckd\\b|creatinine|cystatin|kidney|renal|albumin.*urin|uacr|microalbuminuria|nephro",
    "Hepatic"          = "\\balt\\b|\\bast\\b|alanine amino|aspartate amino|liver|\\bnafld\\b|\\bnash\\b|gamma.glutamyl|\\bggt\\b|bilirubin|cirrhosis|hepat",
    "Body_composition" = "lean mass|fat.free mass|\\balst\\b|grip strength|appendicular|muscle mass|sarcopeni|muscle strength|hand grip|skeletal muscle",
    "Cancer"           = "cancer|carcinom|neoplas|tumor|tumour|melanom|lymphom|leukaem|leukemi|myelom",
    "Neuropsychiatric" = "alzheim|parkinson|dementia|schizophren|bipolar|depress|anxiety|neurot|insomnia|sleep|migrain|epilep|multiple scleros|\\bms\\b.*disab|amyotrophic|psycho|autism",
    "Respiratory"      = "\\bfev|\\bfvc|lung function|\\bcopd|pulmonary function|spirometr|pneumonia|respiratory",
    "Endocrine"        = "thyroid|\\btsh\\b|thyroxine|cortisol|testosterone|estrogen|shbg|igf-1|growth hormone|vitamin d|25-hydroxy"
  )
  for (cat_name in names(cats)) {
    if (grepl(cats[[cat_name]], t, perl = TRUE)) return(cat_name)
  }
  return("Other")
}

# ─── Allele harmonization ───────────────────────────────────────────────────
# Returns harmonized beta_outcome (aligned to exposure effect allele) and a
# flag indicating whether harmonization succeeded.
harmonize_alleles <- function(ea_exp, oa_exp, ea_out, oa_out, beta_out) {
  ea_exp <- toupper(ea_exp); oa_exp <- toupper(oa_exp)
  ea_out <- toupper(ea_out); oa_out <- toupper(oa_out)

  complement <- function(a) {
    chartr("ACGT", "TGCA", a)
  }

  if (ea_exp == ea_out && oa_exp == oa_out) {
    return(list(beta_harmonized = beta_out, harmonized = TRUE, action = "forward"))
  }
  if (ea_exp == oa_out && oa_exp == ea_out) {
    return(list(beta_harmonized = -beta_out, harmonized = TRUE, action = "flipped"))
  }
  # Try strand flip
  ea_out_c <- complement(ea_out); oa_out_c <- complement(oa_out)
  if (ea_exp == ea_out_c && oa_exp == oa_out_c) {
    return(list(beta_harmonized = beta_out, harmonized = TRUE, action = "strand_flip_forward"))
  }
  if (ea_exp == oa_out_c && oa_exp == ea_out_c) {
    return(list(beta_harmonized = -beta_out, harmonized = TRUE, action = "strand_flip_flipped"))
  }
  # Palindromic or ambiguous
  return(list(beta_harmonized = NA_real_, harmonized = FALSE, action = "failed"))
}

# ─── Wald ratio + delta method SE ────────────────────────────────────────────
wald_ratio <- function(beta_out, se_out, beta_exp, se_exp) {
  mr_b <- beta_out / beta_exp
  mr_se <- sqrt(se_out^2 / beta_exp^2 + beta_out^2 * se_exp^2 / beta_exp^4)
  mr_p <- 2 * pnorm(-abs(mr_b / mr_se))
  list(mr_beta = mr_b, mr_se = mr_se, mr_p = mr_p,
       mr_ci_lo = mr_b - 1.96 * mr_se, mr_ci_hi = mr_b + 1.96 * mr_se)
}

# ─── IVW (fixed-effects) ────────────────────────────────────────────────────
ivw_fe <- function(mr_betas, mr_ses) {
  w <- 1 / mr_ses^2
  ivw_b <- sum(w * mr_betas) / sum(w)
  ivw_se <- sqrt(1 / sum(w))
  ivw_p <- 2 * pnorm(-abs(ivw_b / ivw_se))
  Q <- sum(w * (mr_betas - ivw_b)^2)
  Q_df <- length(mr_betas) - 1
  Q_p <- pchisq(Q, Q_df, lower.tail = FALSE)
  list(ivw_beta = ivw_b, ivw_se = ivw_se, ivw_p = ivw_p,
       ivw_ci_lo = ivw_b - 1.96 * ivw_se, ivw_ci_hi = ivw_b + 1.96 * ivw_se,
       Q = Q, Q_df = Q_df, Q_p = Q_p, n_snps = length(mr_betas))
}

# ─── MR-Egger ───────────────────────────────────────────────────────────────
mr_egger <- function(beta_out_vec, se_out_vec, beta_exp_vec) {
  # Ensure all exposure betas are positive (Bowden orientation)
  sign_flip <- sign(beta_exp_vec)
  bx <- abs(beta_exp_vec)
  by <- beta_out_vec * sign_flip
  se_by <- se_out_vec

  w <- 1 / se_by^2
  mod <- lm(by ~ bx, weights = w)
  coefs <- summary(mod)$coefficients
  egger_beta <- coefs["bx", "Estimate"]
  egger_se   <- coefs["bx", "Std. Error"]
  egger_p    <- coefs["bx", "Pr(>|t|)"]
  intercept  <- coefs["(Intercept)", "Estimate"]
  intercept_se <- coefs["(Intercept)", "Std. Error"]
  intercept_p  <- coefs["(Intercept)", "Pr(>|t|)"]
  list(egger_beta = egger_beta, egger_se = egger_se, egger_p = egger_p,
       intercept = intercept, intercept_se = intercept_se, intercept_p = intercept_p)
}

# ─── Weighted median ────────────────────────────────────────────────────────
weighted_median_mr <- function(mr_betas, mr_ses, n_boot = 1000) {
  w <- 1 / mr_ses^2
  w_norm <- w / sum(w)
  ord <- order(mr_betas)
  cum_w <- cumsum(w_norm[ord])
  idx <- min(which(cum_w >= 0.5))
  wm_beta <- mr_betas[ord[idx]]

  # Bootstrap SE
  boot_betas <- replicate(n_boot, {
    b_boot <- rnorm(length(mr_betas), mr_betas, mr_ses)
    ord_b <- order(b_boot)
    cum_b <- cumsum(w_norm[ord_b])
    b_boot[ord_b[min(which(cum_b >= 0.5))]]
  })
  wm_se <- sd(boot_betas)
  wm_p <- 2 * pnorm(-abs(wm_beta / wm_se))
  list(wm_beta = wm_beta, wm_se = wm_se, wm_p = wm_p)
}

# ─── Query PheWAS for all variants of a protein ─────────────────────────────
query_phewas_variants <- function(variants) {
  results_list <- list()
  for (v in variants) {
    cat("  Querying OpenGWAS for", v, "...\n")
    tryCatch({
      res <- phewas(variants = v, pval = 0.01,
                    batch = c("ieu-a", "ieu-b", "ukb-b", "ukb-d",
                              "ebi-a", "bbj-a", "finn-b"))
      if (!is.null(res) && nrow(res) > 0) {
        results_list[[v]] <- as.data.table(res)
        cat("    ->", nrow(res), "associations\n")
      } else {
        cat("    -> 0 associations\n")
      }
    }, error = function(e) {
      cat("    -> ERROR:", conditionMessage(e), "\n")
    })
    Sys.sleep(2)
  }
  if (length(results_list) == 0) return(NULL)
  rbindlist(results_list, fill = TRUE, idcol = "query_variant")
}

# ─── Run MR for one exposure tier (UKB-PPP or deCODE) ───────────────────────
run_mr_tier <- function(gene, tier_name, inst_dt, phewas_dt, out_dir) {
  n_inst <- nrow(inst_dt)
  is_ukb_tier <- tier_name == "UKB-PPP"

  cat("\n  --- Tier:", tier_name, "(", n_inst, "instruments ) ---\n")
  cat("  Platform:", inst_dt$platform[1], "| Pop:", inst_dt$population[1], "\n")

  # Flag sample overlap. is_ukb_outcome is precomputed (metadata-aware) in
  # analyze_protein(); fall back to prefix matching if absent for any reason.
  phewas_dt[, outcome_batch := sub("-[^-]+$", "", sub("^([^-]+-[^-]+)-.*", "\\1", id))]
  if (!"is_ukb_outcome" %in% names(phewas_dt)) {
    phewas_dt[, is_ukb_outcome := any(sapply(UKB_BATCHES, function(b) startsWith(id, b))),
              by = seq_len(nrow(phewas_dt))]
  }
  phewas_dt[, sample_overlap := is_ukb_outcome & is_ukb_tier]

  # For UKB-PPP tier, exclude UKB outcomes
  if (is_ukb_tier) {
    n_before <- nrow(phewas_dt)
    dt_use <- phewas_dt[sample_overlap == FALSE]
    cat("  Excluded", n_before - nrow(dt_use), "UKB-outcome associations (sample overlap)\n")
    cat("  Remaining:", nrow(dt_use), "\n")
  } else {
    dt_use <- copy(phewas_dt)
    cat("  No exclusions (deCODE exposure, no overlap with any outcome cohort)\n")
    cat("  Total:", nrow(dt_use), "\n")
  }

  if (nrow(dt_use) == 0) return(NULL)

  # Get unique outcome studies
  outcome_ids <- unique(dt_use$id)
  cat("  Unique outcome studies:", length(outcome_ids), "\n")

  # Per-outcome MR
  mr_results <- list()

  for (oid in outcome_ids) {
    out_rows <- dt_use[id == oid]
    trait_name <- out_rows$trait[1]

    # For each instrument, find matching outcome row and harmonize
    harmonized <- list()
    for (i in seq_len(n_inst)) {
      v <- inst_dt$rsid[i]
      orow <- out_rows[rsid == v]
      if (nrow(orow) == 0) next

      h <- harmonize_alleles(inst_dt$ea_exp[i], inst_dt$oa_exp[i],
                             orow$ea[1], orow$nea[1], orow$beta[1])
      if (!h$harmonized) next

      harmonized[[length(harmonized) + 1]] <- list(
        rsid = v,
        beta_exp = inst_dt$beta_exp[i],
        se_exp = inst_dt$se_exp[i],
        beta_out_harmonized = h$beta_harmonized,
        se_out = orow$se[1],
        p_out = orow$p[1],
        eaf_out = orow$eaf[1],
        n_out = orow$n[1],
        action = h$action
      )
    }

    if (length(harmonized) == 0) next

    h_dt <- rbindlist(harmonized)

    # Compute per-SNP Wald ratios
    h_dt[, c("mr_beta", "mr_se", "mr_p", "mr_ci_lo", "mr_ci_hi") :=
           wald_ratio(beta_out_harmonized, se_out, beta_exp, se_exp)]

    # Primary MR estimate
    if (nrow(h_dt) == 1) {
      # Single instrument: Wald ratio
      primary <- list(
        method = "Wald ratio",
        mr_beta = h_dt$mr_beta[1], mr_se = h_dt$mr_se[1], mr_p = h_dt$mr_p[1],
        mr_ci_lo = h_dt$mr_ci_lo[1], mr_ci_hi = h_dt$mr_ci_hi[1],
        n_snps = 1, Q = NA, Q_p = NA,
        egger_intercept = NA, egger_intercept_p = NA,
        wm_beta = NA, wm_p = NA
      )
    } else {
      # Multi-instrument: IVW + Egger + weighted median
      ivw <- ivw_fe(h_dt$mr_beta, h_dt$mr_se)
      primary <- list(
        method = paste0("IVW (", nrow(h_dt), " SNPs)"),
        mr_beta = ivw$ivw_beta, mr_se = ivw$ivw_se, mr_p = ivw$ivw_p,
        mr_ci_lo = ivw$ivw_ci_lo, mr_ci_hi = ivw$ivw_ci_hi,
        n_snps = ivw$n_snps, Q = ivw$Q, Q_p = ivw$Q_p,
        egger_intercept = NA, egger_intercept_p = NA,
        wm_beta = NA, wm_p = NA
      )
      # Sensitivity analyses need >= 3 instruments
      if (nrow(h_dt) >= 3) {
        eg <- tryCatch(
          mr_egger(h_dt$beta_out_harmonized, h_dt$se_out, h_dt$beta_exp),
          error = function(e) list(intercept = NA, intercept_p = NA)
        )
        primary$egger_intercept <- eg$intercept
        primary$egger_intercept_p <- eg$intercept_p

        wm <- tryCatch(
          weighted_median_mr(h_dt$mr_beta, h_dt$mr_se),
          error = function(e) list(wm_beta = NA, wm_p = NA)
        )
        primary$wm_beta <- wm$wm_beta
        primary$wm_p <- wm$wm_p
      }
    }

    mr_results[[length(mr_results) + 1]] <- data.table(
      gene          = gene,
      tier          = tier_name,
      platform      = inst_dt$platform[1],
      outcome_id    = oid,
      trait         = trait_name,
      trait_category = categorize_trait(trait_name),
      n_outcome     = h_dt$n_out[1],
      is_ukb_outcome = out_rows$is_ukb_outcome[1],
      sample_overlap = FALSE,
      method        = primary$method,
      n_instruments = primary$n_snps,
      mr_beta       = primary$mr_beta,
      mr_se         = primary$mr_se,
      mr_p          = primary$mr_p,
      mr_ci_lo      = primary$mr_ci_lo,
      mr_ci_hi      = primary$mr_ci_hi,
      Q             = primary$Q,
      Q_p           = primary$Q_p,
      egger_intercept   = primary$egger_intercept,
      egger_intercept_p = primary$egger_intercept_p,
      wm_beta       = primary$wm_beta,
      wm_p          = primary$wm_p,
      instruments   = paste(h_dt$rsid, collapse = ";"),
      harmonize_actions = paste(h_dt$action, collapse = ";")
    )
  }

  if (length(mr_results) == 0) return(NULL)
  mr_dt <- rbindlist(mr_results)

  # Significance thresholds
  n_tests <- nrow(mr_dt)
  bonf <- 0.05 / n_tests
  mr_dt[, bonferroni_sig := mr_p < bonf]
  mr_dt[, fdr_p := p.adjust(mr_p, method = "BH")]
  mr_dt[, fdr_sig := fdr_p < 0.05]
  mr_dt[, bonf_threshold := bonf]
  mr_dt[, n_tests := n_tests]
  setorder(mr_dt, mr_p)

  # Save
  tier_label <- tolower(gsub("[- ]", "_", tier_name))
  fwrite(mr_dt, file.path(out_dir, paste0(gene, "_mr_", tier_label, "_full.csv")))

  sig_dt <- mr_dt[bonferroni_sig == TRUE | fdr_sig == TRUE]
  if (nrow(sig_dt) > 0) {
    fwrite(sig_dt, file.path(out_dir, paste0(gene, "_mr_", tier_label, "_significant.csv")))
  }

  cat("  Results:", nrow(mr_dt), "outcomes tested\n")
  cat("  Bonferroni (", format(bonf, scientific = TRUE, digits = 2), "):", sum(mr_dt$bonferroni_sig), "\n")
  cat("  FDR 5%:", sum(mr_dt$fdr_sig), "\n")

  return(mr_dt)
}

# ─── Manhattan plot ──────────────────────────────────────────────────────────
make_manhattan <- function(mr_dt, gene, tier_name, out_dir) {
  plot_dt <- copy(mr_dt[!is.na(mr_p) & mr_p > 0])
  if (nrow(plot_dt) < 5) return(invisible(NULL))

  plot_dt[, neglog10p := -log10(mr_p)]
  cap_val <- quantile(plot_dt$neglog10p, 0.999, na.rm = TRUE) * 1.1
  plot_dt[neglog10p > cap_val, neglog10p := cap_val]

  cat_counts <- plot_dt[, .N, by = trait_category]
  setorder(cat_counts, -N)
  cat_order <- cat_counts$trait_category

  plot_dt[, trait_category := factor(trait_category, levels = cat_order)]
  plot_dt <- plot_dt[order(trait_category, mr_p)]
  plot_dt[, x_idx := seq_len(.N)]

  cat_breaks <- plot_dt[, .(mid = median(x_idx)), by = trait_category]
  bonf <- mr_dt$bonf_threshold[1]

  n_cats <- length(cat_order)
  pal <- rep(c("#2166AC", "#B2182B", "#4DAF4A", "#984EA3", "#FF7F00",
               "#A65628", "#F781BF", "#377EB8", "#E41A1C", "#999999",
               "#66C2A5", "#FC8D62", "#E78AC3"), length.out = n_cats)
  names(pal) <- cat_order

  p <- ggplot(plot_dt, aes(x = x_idx, y = neglog10p, colour = trait_category)) +
    geom_point(size = 1.2, alpha = 0.7) +
    geom_hline(yintercept = -log10(bonf), linetype = "dashed", colour = "red", linewidth = 0.5) +
    annotate("text", x = max(plot_dt$x_idx) * 0.98, y = -log10(bonf) + 0.3,
             label = "Bonferroni", hjust = 1, colour = "red", size = 3) +
    scale_colour_manual(values = pal, name = "Category") +
    scale_x_continuous(breaks = cat_breaks$mid, labels = cat_breaks$trait_category) +
    labs(
      title = sprintf("PheWAS-MR v2: %s (%s tier)", gene, tier_name),
      subtitle = sprintf("N outcomes = %s | Method: %s | No sample overlap",
                         format(nrow(mr_dt), big.mark = ","),
                         ifelse(nrow(mr_dt[method != "Wald ratio"]) > 0, "IVW/Wald", "Wald ratio")),
      x = "Trait category", y = expression(-log[10](P[MR]))
    ) +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          legend.position = "right", panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold"))

  tier_label <- tolower(gsub("[- ]", "_", tier_name))
  plot_w <- max(10, n_cats * 1.2)
  ggsave(file.path(out_dir, paste0(gene, "_mr_", tier_label, "_manhattan.pdf")),
         p, width = plot_w, height = 7, dpi = 300)
  ggsave(file.path(out_dir, paste0(gene, "_mr_", tier_label, "_manhattan.png")),
         p, width = plot_w, height = 7, dpi = 300)
}

# ─── Run full analysis for one protein ───────────────────────────────────────
run_protein <- function(prot) {
  gene <- prot$gene
  prot_dir <- file.path(OUT_DIR, gene)
  dir.create(prot_dir, recursive = TRUE, showWarnings = FALSE)

  cat("\n", strrep("=", 70), "\n")
  cat("  ", gene, "\n")
  cat(strrep("=", 70), "\n")

  # Collect all unique variants
  all_vars <- unique(c(prot$ukb_ppp$rsid, prot$decode$rsid))
  cat("  All instruments:", paste(all_vars, collapse = ", "), "\n")

  # Query PheWAS
  phewas_dt <- query_phewas_variants(all_vars)
  if (is.null(phewas_dt)) {
    cat("  No PheWAS results. Skipping.\n")
    return(NULL)
  }

  # Flag UK Biobank-derived outcomes once (metadata-aware), so both tiers share
  # a consistent provenance call and the UKB-PPP tier excludes true overlaps.
  ukb_flags <- flag_ukb_outcomes(phewas_dt$id)
  phewas_dt[, is_ukb_outcome := ukb_flags[id]]
  n_ukb <- sum(phewas_dt$is_ukb_outcome)
  cat("  UKB-derived outcomes flagged:", n_ukb, "of", nrow(phewas_dt),
      "associations (metadata-aware)\n")

  # Save raw PheWAS results
  fwrite(phewas_dt, file.path(prot_dir, paste0(gene, "_phewas_raw.csv")))

  # Run MR for each tier
  mr_ukb <- run_mr_tier(gene, "UKB-PPP", prot$ukb_ppp, copy(phewas_dt), prot_dir)
  mr_dec <- run_mr_tier(gene, "deCODE",  prot$decode,   copy(phewas_dt), prot_dir)

  # Manhattan plots
  if (!is.null(mr_ukb)) make_manhattan(mr_ukb, gene, "UKB-PPP", prot_dir)
  if (!is.null(mr_dec)) make_manhattan(mr_dec, gene, "deCODE", prot_dir)

  return(list(gene = gene, mr_ukb = mr_ukb, mr_dec = mr_dec))
}

# ─── Print summary ──────────────────────────────────────────────────────────
print_tier_summary <- function(mr_dt, gene, tier) {
  if (is.null(mr_dt) || nrow(mr_dt) == 0) {
    cat("    (no results)\n")
    return()
  }

  cat(sprintf("    Outcomes tested:      %s\n", format(nrow(mr_dt), big.mark = ",")))
  cat(sprintf("    MR method:            %s\n", mr_dt$method[1]))
  cat(sprintf("    N instruments:        %d\n", mr_dt$n_instruments[1]))
  cat(sprintf("    Bonferroni threshold: %s\n", format(mr_dt$bonf_threshold[1], scientific = TRUE, digits = 2)))
  cat(sprintf("    Bonferroni sig:       %d\n", sum(mr_dt$bonferroni_sig)))
  cat(sprintf("    FDR sig:              %d\n", sum(mr_dt$fdr_sig)))

  # Heterogeneity / pleiotropy (multi-instrument only)
  if (any(!is.na(mr_dt$Q_p))) {
    cat(sprintf("    Cochran Q P (top):    %s\n", format(mr_dt$Q_p[1], scientific = TRUE, digits = 3)))
  }
  if (any(!is.na(mr_dt$egger_intercept_p))) {
    cat(sprintf("    Egger intercept P:    %s\n", format(mr_dt$egger_intercept_p[1], scientific = TRUE, digits = 3)))
  }

  # Category summary
  cs <- mr_dt[, .(n = .N, n_bonf = sum(bonferroni_sig), n_fdr = sum(fdr_sig),
                   top_trait = trait[which.min(mr_p)],
                   top_mr_beta = mr_beta[which.min(mr_p)],
                   top_mr_p = min(mr_p)), by = trait_category]
  setorder(cs, top_mr_p)

  cat("\n    Category-level results:\n")
  cat(sprintf("    %-20s %5s %5s %5s  %-32s %9s %10s\n",
              "Category", "N", "Bonf", "FDR", "Top hit", "MR_beta", "MR_P"))
  cat("    ", strrep("-", 95), "\n")
  for (i in seq_len(nrow(cs))) {
    cat(sprintf("    %-20s %5d %5d %5d  %-32s %9.4f %10s\n",
                cs$trait_category[i], cs$n[i], cs$n_bonf[i], cs$n_fdr[i],
                substr(cs$top_trait[i], 1, 32),
                cs$top_mr_beta[i],
                format(cs$top_mr_p[i], scientific = TRUE, digits = 2)))
  }

  # Safety flags
  safety_cats <- c("Bone", "Joint", "Vascular", "Inflammatory", "Coagulation",
                   "Renal", "Hepatic", "Cancer", "Neuropsychiatric")
  safety_hits <- mr_dt[bonferroni_sig == TRUE & trait_category %in% safety_cats]

  if (nrow(safety_hits) > 0) {
    cat("\n    SAFETY FLAGS (Bonferroni):\n")
    cat("    MR_beta = per 1-SD increase in protein\n\n")
    for (i in seq_len(min(nrow(safety_hits), 20))) {
      cat(sprintf("    [!] \"%s\" | MR_beta=%.4f [%.4f, %.4f] | P=%s | %s | %s\n",
                  safety_hits$trait[i],
                  safety_hits$mr_beta[i], safety_hits$mr_ci_lo[i], safety_hits$mr_ci_hi[i],
                  format(safety_hits$mr_p[i], scientific = TRUE, digits = 2),
                  safety_hits$trait_category[i],
                  safety_hits$method[i]))
    }
    if (nrow(safety_hits) > 20) cat(sprintf("    ... and %d more\n", nrow(safety_hits) - 20))
  }

  # Body composition confirmatory
  bc <- mr_dt[(bonferroni_sig == TRUE | fdr_sig == TRUE) & trait_category == "Body_composition"]
  if (nrow(bc) > 0) {
    cat("\n    CONFIRMATORY BODY COMPOSITION:\n")
    for (i in seq_len(nrow(bc))) {
      cat(sprintf("    [+] \"%s\" | MR_beta=%.4f [%.4f, %.4f] | P=%s | %s\n",
                  bc$trait[i], bc$mr_beta[i], bc$mr_ci_lo[i], bc$mr_ci_hi[i],
                  format(bc$mr_p[i], scientific = TRUE, digits = 2),
                  ifelse(bc$bonferroni_sig[i], "BONF", "FDR")))
    }
  }
}

# ─── Main ────────────────────────────────────────────────────────────────────
cat("PheWAS-MR v2 Safety Scan\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
cat("Design: Two-sample MR with sample overlap exclusion\n")
cat("  - UKB-PPP tier: excludes UKB-based outcome GWAS\n")
cat("  - deCODE tier: no exclusions (Iceland vs all outcomes)\n")
cat("  - Allele harmonization: explicit ea/oa matching with strand flips\n")
cat("  - Multi-instrument: IVW + MR-Egger + weighted median\n")
cat("  - Single-instrument: Wald ratio + delta-method SE\n\n")

tryCatch({
  api_status <- api_status()
  cat("OpenGWAS API status:", api_status$`API version`, "\n")
}, error = function(e) cat("API check:", conditionMessage(e), "\n"))

results <- list()
# Optionally restrict to a subset of proteins via env var, e.g. PHEWAS_GENES=PROC
.gene_filter <- Sys.getenv("PHEWAS_GENES", "")
.run_genes <- if (nzchar(.gene_filter)) trimws(strsplit(.gene_filter, ",")[[1]]) else names(instruments)
cat("Proteins to scan:", paste(.run_genes, collapse = ", "), "\n\n")
for (pname in .run_genes) {
  results[[pname]] <- tryCatch(
    run_protein(instruments[[pname]]),
    error = function(e) {
      cat("ERROR:", pname, "-", conditionMessage(e), "\n")
      traceback()
      NULL
    }
  )
}

# Final summary
cat("\n\n", strrep("=", 80), "\n")
cat("            PheWAS-MR v2 SAFETY SCAN — FINAL SUMMARY\n")
cat(strrep("=", 80), "\n\n")

for (res in results) {
  if (is.null(res)) next
  cat(strrep("-", 70), "\n")
  cat(" ", res$gene, "\n")
  cat(strrep("-", 70), "\n\n")

  cat("  UKB-PPP tier (non-UKB outcomes only, no sample overlap):\n")
  print_tier_summary(res$mr_ukb, res$gene, "UKB-PPP")

  cat("\n  deCODE tier (all outcomes, fully independent two-sample):\n")
  print_tier_summary(res$mr_dec, res$gene, "deCODE")
  cat("\n")
}

# Combined output
combined <- rbindlist(lapply(results, function(r) {
  if (is.null(r)) return(data.table())
  rbindlist(list(r$mr_ukb, r$mr_dec), fill = TRUE)
}), fill = TRUE)

if (nrow(combined) > 0) {
  fwrite(combined, file.path(OUT_DIR, "combined_mr_all.csv"))
  sig <- combined[bonferroni_sig == TRUE | fdr_sig == TRUE]
  if (nrow(sig) > 0) fwrite(sig, file.path(OUT_DIR, "combined_mr_significant.csv"))
  cat("Combined results:", nrow(combined), "total,", nrow(sig), "significant\n")
}

cat("\nOutput directory:", OUT_DIR, "\n")
cat("Finished:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Done.\n")
