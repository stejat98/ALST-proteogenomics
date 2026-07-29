#!/usr/bin/env Rscript
# ALST PWAS volcano + BMI/STEP1 and HbA1c/STEP2 concordance quadrants (y = ALST beta).
# V3: Overlays 25 triple-concordant proteins (PWAS + ST10 MR + deCODE MR, same direction)
#     as filled squares with gene labels.  All other logic identical to v2.



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

cat("=== ALST × Trial quadrant stacked figure (v3: triple-concordant overlay) ===\n\n")

outdir <- Sys.getenv(
  "ALST_QUADRANT_OUTDIR",
  RESULTS_DIR
)
ALST_CSV <- Sys.getenv(
  "ALST_PWAS_RESULTS",
  file.path(RESULTS_DIR, "ALST_PWAS_all_proteins_adj_BMI_GlycStatus.csv")
)
CODING143 <- Sys.getenv(
  "OLINK_CODING143",
  CODING143
)
MR_TABLE_DIR <- file.path(PIPE, "results/twosampleMR/supplemental_tables")
MASTER_TABLE <- file.path(RESULTS_DIR, "ALST_master_evidence_table.csv")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(ALST_CSV), file.exists(CODING143), file.exists(MASTER_TABLE))

# ─── Triple-concordant proteins from master evidence table ───
master <- fread(MASTER_TABLE)
tc_genes <- master[n_evidence_streams == 3 & triple_concordant == TRUE, gene]
cat("Triple-concordant proteins (3/3 streams, same direction):", length(tc_genes), "\n")
cat("  ", paste(tc_genes, collapse = ", "), "\n\n")

# ─── Load STEP + reverse obs data ───
step1   <- read.csv(STEP1_CSV)
step2   <- read.csv(STEP2_CSV)
rev_obs <- read.csv(REVERSE_PEWAS_CSV)
prot_map <- step1 %>% dplyr::select(Exposure, code) %>% distinct()

QUAD_HIGHLIGHT_GENES <- c(
  "IGF1", "IGFBP2", "IGFBP3", "GHR", "GDF15", "ACAN", "LEP", "CRP", "FGF21"
)

REP <- list(
  seed = 42L,
  max.overlaps = Inf,
  box.padding  = grid::unit(0.75, "lines"),
  point.padding = grid::unit(0.65, "lines"),
  min.segment.length = 0,
  segment.size  = 0.55,
  segment.color = "grey10",
  force = 2.35,
  force_pull = 1.35
)

# ─── Build quadrant data (unchanged from v2) ───
build_quadrant_df <- function(pheno, stratum, mr_file, step_subgroup, trial_mode) {
  rev_sub <- rev_obs %>%
    filter(.data$Phenotype == pheno, .data$Stratum == stratum) %>%
    left_join(prot_map, by = c("Protein" = "Exposure")) %>%
    filter(!is.na(.data$code))

  bidir <- read.csv(mr_file, check.names = FALSE)
  rev_beta_col <- grep("Rev.*IVW.*Beta|Rev.*Beta", names(bidir), value = TRUE)[1]
  rev_p_col   <- grep("Rev.*IVW.*P|Rev.*P.value", names(bidir), value = TRUE)[1]
  bidir$Rev_Beta <- as.numeric(bidir[[rev_beta_col]])
  bidir$Rev_P    <- as.numeric(bidir[[rev_p_col]])
  rev_mr_tested <- bidir %>% filter(!is.na(.data$Rev_P)) %>% pull(.data$Protein) %>% unique()
  rev_mr_sig <- bidir %>%
    filter(.data$Rev_P < 0.05) %>%
    dplyr::select(Protein, Rev_Beta) %>%
    rename(code = Protein, Beta_revMR = Rev_Beta)

  step1_sub <- step1 %>%
    filter(.data$Phenotype == pheno, .data$Subgroup == step_subgroup) %>%
    dplyr::select(code, effect_size, pvalue) %>%
    group_by(.data$code) %>% arrange(.data$pvalue) %>% slice_head(n = 1) %>% ungroup() %>%
    rename(Estimate_STEP1 = effect_size, Pval_STEP1 = pvalue)

  step2_sub <- step2 %>%
    filter(.data$Phenotype == pheno, .data$Subgroup == step_subgroup) %>%
    dplyr::select(code, effect_size, pvalue) %>%
    group_by(.data$code) %>% arrange(.data$pvalue) %>% slice_head(n = 1) %>% ungroup() %>%
    rename(Estimate_STEP2 = effect_size, Pval_STEP2 = pvalue)

  step_merged <- full_join(step1_sub, step2_sub, by = "code")

  if (trial_mode == "step1") {
    step_merged$ESTIMATE_TRIAL <- step_merged$Estimate_STEP1
    step_merged$Pval_TRIAL     <- step_merged$Pval_STEP1
  } else {
    step_merged$ESTIMATE_TRIAL <- step_merged$Estimate_STEP2
    step_merged$Pval_TRIAL     <- step_merged$Pval_STEP2
  }

  rev_for_merge <- rev_sub %>%
    dplyr::select(code, Beta_obs_rev = estimate, Pval_obs_rev = p.value)
  n_rev <- nrow(rev_for_merge)
  bonf  <- 0.05 / n_rev

  plot_df <- step_merged %>%
    inner_join(rev_for_merge, by = "code") %>%
    filter(.data$Pval_obs_rev < bonf, .data$Pval_TRIAL < 0.05) %>%
    left_join(rev_mr_sig, by = "code") %>%
    group_by(.data$code) %>% slice_head(n = 1) %>% ungroup()

  plot_df$rev_mr_tested <- plot_df$code %in% rev_mr_tested
  plot_df$rev_mr_sig    <- !is.na(plot_df$Beta_revMR)
  plot_df$concordant    <- plot_df$rev_mr_sig &
    (sign(plot_df$Beta_revMR) == sign(plot_df$Beta_obs_rev))

  plot_df$quadrant_detail <- factor(
    (plot_df$Beta_obs_rev > 0) + 2 * (plot_df$ESTIMATE_TRIAL > 0),
    levels = 0:3, labels = c("Q3", "Q4", "Q2", "Q1")
  )
  plot_df
}

bmi_df   <- build_quadrant_df("BMI", "non_T2D",
  file.path(MR_TABLE_DIR, "Table_Bidirectional_MR_BMI_Full.csv"), "non T2D", "step1")
hba1c_df <- build_quadrant_df("HbA1c", "non_T2D",
  file.path(MR_TABLE_DIR, "Table_Bidirectional_MR_HbA1c_Full.csv"), "non T2D", "step2")
cat("BMI quadrant proteins:", nrow(bmi_df), "\n")
cat("HbA1c quadrant proteins:", nrow(hba1c_df), "\n")

# ─── ALST PWAS (full panel) ───
coding143 <- read.delim(CODING143, stringsAsFactors = FALSE, quote = "")
coding143 <- coding143 %>%
  mutate(gene = sub(";.*", "", .data$meaning), olink_idx = as.character(.data$coding)) %>%
  dplyr::select(olink_idx, gene)

alst_raw  <- fread(ALST_CSV)
alst_prot <- alst_raw[grepl("scale\\(protein_x", term)]
alst_prot[, olink_idx := sub("^protein_x\\.", "", Exposure)]
alst_prot <- merge(alst_prot, coding143, by = "olink_idx", all.x = TRUE)
alst_prot[is.na(gene) | gene == "", code := paste0("idx.", olink_idx)]
alst_prot[!is.na(gene) & gene != "", code := gene]

stopifnot(!anyDuplicated(alst_prot$Exposure), nrow(alst_prot) > 0L)
cat("ALST PWAS proteins (full panel):", nrow(alst_prot), "\n")

alst_slim <- alst_prot[, .(code, ALST_beta = estimate, ALST_se = std.error, ALST_p = p.value)]
alst_slim[, ALST_FDR  := p.adjust(ALST_p, method = "BH")]
alst_slim[, ALST_Bonf := p.adjust(ALST_p, method = "bonferroni")]

n_fdr  <- sum(alst_slim$ALST_FDR < 0.05)
n_bonf <- sum(alst_slim$ALST_Bonf < 0.05)
cat(sprintf("  FDR < 0.05: %d / %d\n", n_fdr, nrow(alst_slim)))
cat(sprintf("  Bonferroni < 0.05: %d / %d\n", n_bonf, nrow(alst_slim)))

bmi_alst   <- bmi_df   %>% inner_join(as.data.frame(alst_slim), by = "code")
hba1c_alst <- hba1c_df %>% inner_join(as.data.frame(alst_slim), by = "code")
cat("BMI quadrants with ALST PWAS:", nrow(bmi_alst), "\n")
cat("HbA1c quadrants with ALST PWAS:", nrow(hba1c_alst), "\n")

# Report which triple-concordant genes are in each quadrant panel
cat("\nTriple-concordant in BMI quadrant:",
    sum(bmi_alst$code %in% tc_genes), "/", length(tc_genes), "\n")
cat("Triple-concordant in HbA1c quadrant:",
    sum(hba1c_alst$code %in% tc_genes), "/", length(tc_genes), "\n")

# ──── Panel A: ALST volcano (with triple-concordant squares) ────
prot_plot <- as.data.frame(alst_prot) %>%
  mutate(
    neg_log10p = -log10(pmax(p.value, 1e-300)),
    FDR = p.adjust(p.value, method = "BH"),
    sig = ifelse(FDR < 0.05, "FDR < 0.05", "NS"),
    gene = code,
    is_tc = code %in% tc_genes
  )

n_test    <- nrow(prot_plot)
bonf_line <- -log10(0.05 / n_test)

tc_volcano <- prot_plot %>% filter(is_tc)
label_top  <- prot_plot %>% arrange(p.value) %>% slice_head(n = 35L)
label_tc   <- tc_volcano
label_volcano <- bind_rows(label_top, label_tc) %>% distinct(gene, .keep_all = TRUE)

p_volcano <- ggplot(prot_plot, aes(x = estimate, y = neg_log10p)) +
  geom_point(
    data = prot_plot %>% filter(sig == "NS", !is_tc),
    color = "grey70", size = 1.35, alpha = 0.45
  ) +
  geom_point(
    data = prot_plot %>% filter(sig == "FDR < 0.05", estimate > 0, !is_tc),
    color = "steelblue", size = 1.85, alpha = 0.78
  ) +
  geom_point(
    data = prot_plot %>% filter(sig == "FDR < 0.05", estimate < 0, !is_tc),
    color = "firebrick", size = 1.85, alpha = 0.78
  ) +
  geom_point(
    data = tc_volcano %>% filter(estimate > 0),
    shape = 15, color = "steelblue", size = 3.5, alpha = 1
  ) +
  geom_point(
    data = tc_volcano %>% filter(estimate < 0),
    shape = 15, color = "firebrick", size = 3.5, alpha = 1
  ) +
  geom_point(
    data = tc_volcano,
    shape = 0, stroke = 0.7, color = "black", size = 3.8, alpha = 1
  ) +
  geom_hline(yintercept = bonf_line, linetype = "dotted", color = "grey45", linewidth = 0.35) +
  annotate("text", x = Inf, y = bonf_line, label = " Bonferroni 0.05",
           hjust = 0, vjust = -0.35, size = 3, color = "grey35") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_text_repel(
    data = label_volcano,
    aes(label = gene),
    size = 3.65, fontface = "bold", color = "black",
    bg.color = "white", bg.r = 0.18,
    seed = REP$seed, max.overlaps = REP$max.overlaps,
    box.padding = REP$box.padding, point.padding = REP$point.padding,
    min.segment.length = REP$min.segment.length,
    segment.size = REP$segment.size, segment.color = REP$segment.color,
    force = REP$force, force_pull = REP$force_pull,
    show.legend = FALSE
  ) +
  theme_minimal(base_size = 12) +
  xlab(expression(paste("Beta (SD ALST per 1 SD protein)"))) +
  ylab(expression(-log[10](italic(p)))) +
  ggtitle(sprintf(
    "A. ALST proteome-wide association (N = %s proteins; squares = triple-concordant MR)",
    format(n_test, big.mark = ",")
  )) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 12))

# ──── Quadrant panels (with triple-concordant overlay) ────
make_alst_quadrant_plot <- function(df, phenotype_label, panel_letter) {
  quad_colors <- c("Q3" = "blue", "Q4" = "darkgreen", "Q2" = "red", "Q1" = "darkorange")

  df$highlight <- ifelse(df$concordant, "Rev-MR Concordant", "Other")
  df$ALST_sig  <- df$ALST_FDR < 0.05
  df$is_tc     <- df$code %in% tc_genes

  set.seed(42)
  df$qx     <- as.integer(df$quadrant_detail)
  df$qxdraw <- df$qx + stats::runif(nrow(df), min = -0.15, max = 0.15)

  quad_summary <- df %>%
    group_by(quadrant_detail) %>%
    summarise(n = dplyr::n(), median_ALST_beta = median(ALST_beta),
              n_sig = sum(ALST_sig), n_conc = sum(concordant),
              n_tc = sum(is_tc), .groups = "drop")
  cat(sprintf("\n  %s — ALST by quadrant:\n", phenotype_label))
  print(as.data.frame(quad_summary))

  # Labels: always label triple-concordant; also label concordant / top ALST
  label_df <- df %>%
    filter(is_tc | concordant | ALST_FDR < 0.001) %>%
    arrange(desc(is_tc), desc(concordant), ALST_p) %>%
    group_by(quadrant_detail) %>% slice_head(n = 8) %>% ungroup()
  forced <- df %>% filter(code %in% QUAD_HIGHLIGHT_GENES)
  label_df <- bind_rows(label_df, forced) %>% distinct(code, .keep_all = TRUE)

  x_tick_labs <- c(
    "Persistent\n(-obs/-trial)",
    "Reversion\n(+obs/-trial)",
    "Reversion\n(-obs/+trial)",
    "Persistent\n(+obs/+trial)"
  )

  p <- ggplot(df, aes(x = qx, y = ALST_beta, color = quadrant_detail)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
    # Background points (non-triple-concordant)
    geom_point(
      data = df %>% filter(!is_tc),
      aes(x = qxdraw, y = ALST_beta, shape = highlight, size = highlight, alpha = highlight),
      show.legend = FALSE
    ) +
    # Triple-concordant: filled squares with black outline
    geom_point(
      data = df %>% filter(is_tc),
      aes(x = qxdraw, y = ALST_beta),
      shape = 15, size = 4, alpha = 1,
      show.legend = FALSE
    ) +
    geom_point(
      data = df %>% filter(is_tc),
      aes(x = qxdraw, y = ALST_beta),
      shape = 0, stroke = 0.7, color = "black", size = 4.3, alpha = 1,
      show.legend = FALSE
    ) +
    # Landmark gene rings
    geom_point(
      data = df %>% filter(code %in% QUAD_HIGHLIGHT_GENES, !is_tc),
      aes(x = qxdraw, y = ALST_beta),
      inherit.aes = FALSE,
      shape = 21, stroke = 0.85, color = "black", fill = NA, size = 3.55, alpha = 1
    ) +
    scale_shape_manual(values = c("Other" = 16, "Rev-MR Concordant" = 16)) +
    scale_size_manual(values = c("Other" = 1.5, "Rev-MR Concordant" = 2.5)) +
    scale_alpha_manual(values = c("Other" = 0.3, "Rev-MR Concordant" = 0.7)) +
    geom_text_repel(
      data = label_df,
      aes(x = qxdraw, y = ALST_beta, label = code),
      inherit.aes = FALSE,
      size = 3.75, fontface = "bold", color = "black", alpha = 1,
      bg.color = "white", bg.r = 0.18,
      seed = REP$seed, max.overlaps = REP$max.overlaps,
      box.padding = REP$box.padding, point.padding = REP$point.padding,
      min.segment.length = REP$min.segment.length,
      segment.size = REP$segment.size, segment.color = REP$segment.color,
      force = REP$force, force_pull = REP$force_pull,
      show.legend = FALSE
    ) +
    scale_color_manual(values = quad_colors, guide = "none") +
    scale_x_continuous(breaks = 1:4, labels = x_tick_labs) +
    theme_minimal(base_size = 12) +
    xlab("Concordance quadrant (UKB reverse obs vs trial protein change)") +
    ylab(expression(paste("ALST ", beta, " (SD per SD protein)"))) +
    ggtitle(sprintf(
      "%s. ALST vs %s quadrants (N = %d; squares = triple-concordant MR)",
      panel_letter, phenotype_label, nrow(df)
    )) +
    theme(plot.title = element_text(face = "bold", size = 12),
          panel.grid.minor = element_blank())
  p
}

p_bmi   <- make_alst_quadrant_plot(bmi_alst,   "BMI / STEP 1",   "B")
p_hba1c <- make_alst_quadrant_plot(hba1c_alst, "HbA1c / STEP 2", "C")

combined <- p_volcano / p_bmi / p_hba1c + plot_layout(heights = c(1, 1, 1))

ggsave(file.path(outdir, "Fig_ALST_Quadrant_Stacked_v3.pdf"),
       combined, width = 10.25, height = 18.5, dpi = 300, device = cairo_pdf)
ggsave(file.path(outdir, "Fig_ALST_Quadrant_Stacked_v3.png"),
       combined, width = 10.25, height = 18.5, dpi = 300)

cat("\nSaved: Fig_ALST_Quadrant_Stacked_v3.pdf / .png\n")
cat("Output dir:", outdir, "\n")
cat("=== Done ===\n")
