#!/usr/bin/env Rscript
# ALST PWAS volcano + BMI/STEP1 and HbA1c/STEP2 concordance quadrants (y = ALST beta).
# Mirrors structure of fig_cad_quadrant_stacked.R / Fig_CAD_Quadrant_Stacked_v2.pdf.



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

cat("=== ALST × Trial concordance quadrant stacked figure ===\n\n")

outdir <- Sys.getenv("ALST_QUADRANT_OUTDIR", FIGURES_DIR)
ALST_CSV <- Sys.getenv(
  "ALST_PWAS_RESULTS",
  file.path(PEWAS_DIR, "ALST_linear_regression_proteomic_glm_results_adjust_all_glycemic_group_adj_BMI.csv")
)
CODING143 <- Sys.getenv(
  "OLINK_CODING143",
  CODING143
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(ALST_CSV), file.exists(CODING143))

step1 <- read.csv(STEP1_CSV)
step2 <- read.csv(STEP2_CSV)
rev_obs <- read.csv(REVERSE_PEWAS_CSV)
prot_map <- step1 %>% dplyr::select(Exposure, code) %>% distinct()

# Genes to ring + force into label set when present (lean mass / metabolism).
QUAD_HIGHLIGHT_GENES <- c(
  "IGF1", "IGFBP2", "IGFBP3", "GHR", "GDF15", "ACAN", "LEP", "CRP", "FGF21"
)

REP <- list(
  seed = 42L,
  max.overlaps = Inf,
  box.padding = grid::unit(0.75, "lines"),
  point.padding = grid::unit(0.65, "lines"),
  min.segment.length = 0,
  segment.size = 0.55,
  segment.color = "grey10",
  force = 2.35,
  force_pull = 1.35
)

build_quadrant_df <- function(pheno, stratum, mr_file, step_subgroup, trial_mode) {
  rev_sub <- rev_obs %>%
    filter(.data$Phenotype == pheno, .data$Stratum == stratum) %>%
    left_join(prot_map, by = c("Protein" = "Exposure")) %>%
    filter(!is.na(.data$code))

  bidir <- read.csv(mr_file, check.names = FALSE)
  rev_beta_col <- grep("Rev.*IVW.*Beta|Rev.*Beta", names(bidir), value = TRUE)[1]
  rev_p_col <- grep("Rev.*IVW.*P|Rev.*P.value", names(bidir), value = TRUE)[1]
  bidir$Rev_Beta <- as.numeric(bidir[[rev_beta_col]])
  bidir$Rev_P <- as.numeric(bidir[[rev_p_col]])
  rev_mr_tested <- bidir %>% filter(!is.na(.data$Rev_P)) %>% pull(.data$Protein) %>% unique()
  rev_mr_sig <- bidir %>%
    filter(.data$Rev_P < 0.05) %>%
    dplyr::select(Protein, Rev_Beta) %>%
    rename(code = Protein, Beta_revMR = Rev_Beta)

  step1_sub <- step1 %>%
    filter(.data$Phenotype == pheno, .data$Subgroup == step_subgroup) %>%
    dplyr::select(code, effect_size, pvalue) %>%
    group_by(.data$code) %>%
    arrange(.data$pvalue) %>%
    slice_head(n = 1) %>%
    ungroup() %>%
    rename(Estimate_STEP1 = effect_size, Pval_STEP1 = pvalue)

  step2_sub <- step2 %>%
    filter(.data$Phenotype == pheno, .data$Subgroup == step_subgroup) %>%
    dplyr::select(code, effect_size, pvalue) %>%
    group_by(.data$code) %>%
    arrange(.data$pvalue) %>%
    slice_head(n = 1) %>%
    ungroup() %>%
    rename(Estimate_STEP2 = effect_size, Pval_STEP2 = pvalue)

  step_merged <- full_join(step1_sub, step2_sub, by = "code")

  if (trial_mode == "step1") {
    step_merged$ESTIMATE_TRIAL <- step_merged$Estimate_STEP1
    step_merged$Pval_TRIAL <- step_merged$Pval_STEP1
  } else {
    step_merged$ESTIMATE_TRIAL <- step_merged$Estimate_STEP2
    step_merged$Pval_TRIAL <- step_merged$Pval_STEP2
  }

  rev_for_merge <- rev_sub %>%
    dplyr::select(code, Beta_obs_rev = estimate, Pval_obs_rev = p.value)
  n_rev <- nrow(rev_for_merge)
  bonf <- 0.05 / n_rev

  plot_df <- step_merged %>%
    inner_join(rev_for_merge, by = "code") %>%
    filter(.data$Pval_obs_rev < bonf, .data$Pval_TRIAL < 0.05) %>%
    left_join(rev_mr_sig, by = "code") %>%
    group_by(.data$code) %>%
    slice_head(n = 1) %>%
    ungroup()

  plot_df$rev_mr_tested <- plot_df$code %in% rev_mr_tested
  plot_df$rev_mr_sig <- !is.na(plot_df$Beta_revMR)
  plot_df$concordant <- plot_df$rev_mr_sig &
    (sign(plot_df$Beta_revMR) == sign(plot_df$Beta_obs_rev))

  plot_df$quadrant_detail <- factor(
    (plot_df$Beta_obs_rev > 0) + 2 * (plot_df$ESTIMATE_TRIAL > 0),
    levels = 0:3,
    labels = c("Q3", "Q4", "Q2", "Q1")
  )

  plot_df
}

bmi_df <- build_quadrant_df(
  "BMI", "non_T2D",
  file.path(outdir, "Table_Bidirectional_MR_BMI_Full.csv"),
  "non T2D", "step1"
)

hba1c_df <- build_quadrant_df(
  "HbA1c", "non_T2D",
  file.path(outdir, "Table_Bidirectional_MR_HbA1c_Full.csv"),
  "non T2D", "step2"
)

cat("BMI quadrant proteins:", nrow(bmi_df), "\n")
cat("HbA1c quadrant proteins:", nrow(hba1c_df), "\n")

# ---- ALST PWAS (validated panel) ----
coding143 <- read.delim(CODING143, stringsAsFactors = FALSE, quote = "")
stopifnot(all(c("coding", "meaning") %in% names(coding143)))
coding143 <- coding143 %>%
  mutate(
    gene = sub(";.*", "", .data$meaning),
    olink_idx = as.character(.data$coding)
  ) %>%
  dplyr::select(olink_idx, gene)

alst_raw <- read.csv(ALST_CSV, check.names = FALSE)
alst_prot <- alst_raw %>%
  filter(grepl("scale(protein_x", .data$term, fixed = TRUE)) %>%
  mutate(olink_idx = sub("^protein_x\\.", "", .data$Exposure)) %>%
  left_join(coding143, by = "olink_idx") %>%
  mutate(
    code = ifelse(is.na(.data$gene) | .data$gene == "",
      paste0("idx.", .data$olink_idx),
      .data$gene
    )
  )

stopifnot(!anyDuplicated(alst_prot$Exposure), nrow(alst_prot) > 0L)

alst_slim <- alst_prot %>%
  dplyr::select(code, ALST_beta = estimate, ALST_se = std.error, ALST_p = p.value)
alst_slim$ALST_FDR <- p.adjust(alst_slim$ALST_p, method = "BH")

bmi_alst <- bmi_df %>% inner_join(alst_slim, by = "code")
hba1c_alst <- hba1c_df %>% inner_join(alst_slim, by = "code")

cat("BMI quadrants with ALST PWAS:", nrow(bmi_alst), "\n")
cat("HbA1c quadrants with ALST PWAS:", nrow(hba1c_alst), "\n")

# ---- Panel A: ALST volcano (no title; matches standalone NM volcano) ----
prot_plot <- alst_prot %>%
  mutate(
    neg_log10p = -log10(pmax(.data$p.value, 1e-300)),
    FDR = p.adjust(.data$p.value, method = "BH"),
    sig = ifelse(.data$FDR < 0.05, "FDR < 0.05", "NS"),
    gene = .data$code
  )

n_test <- nrow(prot_plot)
bonf_line <- -log10(0.05 / n_test)

LANDMARK_VOLCANO <- c(
  "IGF1", "IGFBP1", "IGFBP2", "IGFBP3", "GHR", "GH1", "GDF15", "MSTN",
  "ACAN", "TNFRSF11B", "C1QTNF1", "ANGPTL3", "ANGPTL8", "LEP", "CRP",
  "GDF8", "SOST", "FGF21", "FST", "PLIN1"
)

label_top <- prot_plot %>% arrange(.data$p.value) %>% slice_head(n = 35L)
label_land <- prot_plot %>%
  filter(.data$gene %in% LANDMARK_VOLCANO, .data$p.value < 0.05)
label_volcano <- bind_rows(label_top, label_land) %>% distinct(.data$gene, .keep_all = TRUE)

# Volcano: steelblue = beta>0 (higher protein, higher ALST); firebrick = beta<0.
p_volcano <- ggplot(prot_plot, aes(x = .data$estimate, y = .data$neg_log10p)) +
  geom_point(
    data = prot_plot %>% filter(.data$sig == "NS"),
    color = "grey70", size = 1.35, alpha = 0.45
  ) +
  geom_point(
    data = prot_plot %>% filter(.data$sig == "FDR < 0.05", .data$estimate > 0),
    color = "steelblue", size = 1.85, alpha = 0.78
  ) +
  geom_point(
    data = prot_plot %>% filter(.data$sig == "FDR < 0.05", .data$estimate < 0),
    color = "firebrick", size = 1.85, alpha = 0.78
  ) +
  geom_point(
    data = prot_plot %>% filter(.data$gene %in% LANDMARK_VOLCANO, .data$p.value < 0.05),
    shape = 21, stroke = 0.65, color = "black", fill = NA, size = 3, alpha = 1
  ) +
  geom_hline(yintercept = bonf_line, linetype = "dotted", color = "grey45", linewidth = 0.35) +
  annotate(
    "text",
    x = Inf, y = bonf_line,
    label = " Bonferroni 0.05",
    hjust = 0, vjust = -0.35,
    size = 3, color = "grey35"
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_text_repel(
    data = label_volcano,
    aes(label = .data$gene),
    size = 3.65,
    fontface = "bold",
    color = "black",
    bg.color = "white",
    bg.r = 0.18,
    seed = REP$seed,
    max.overlaps = REP$max.overlaps,
    box.padding = REP$box.padding,
    point.padding = REP$point.padding,
    min.segment.length = REP$min.segment.length,
    segment.size = REP$segment.size,
    segment.color = REP$segment.color,
    force = REP$force,
    force_pull = REP$force_pull,
    show.legend = FALSE
  ) +
  theme_minimal(base_size = 12) +
  xlab(expression(paste("Beta (SD ALST per 1 SD protein)"))) +
  ylab(expression(-log[10](italic(p)))) +
  ggtitle("A. ALST proteome-wide association (validated panel)") +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 13)
  )

# ---- Quadrant panels (ALST on y); no boxplots (CAD v2 style) ----
make_alst_quadrant_plot <- function(df, phenotype_label, panel_letter, use_boxplot = FALSE) {
  quad_colors <- c("Q3" = "blue", "Q4" = "darkgreen", "Q2" = "red", "Q1" = "darkorange")

  df$highlight <- ifelse(df$concordant, "Rev-MR Concordant", "Other")
  df$ALST_sig <- df$ALST_FDR < 0.05

  set.seed(42)
  df$qx <- as.integer(df$quadrant_detail)
  df$qxdraw <- df$qx + stats::runif(nrow(df), min = -0.15, max = 0.15)

  quad_summary <- df %>%
    group_by(.data$quadrant_detail) %>%
    summarise(
      n = dplyr::n(),
      median_ALST_beta = median(.data$ALST_beta),
      n_sig = sum(.data$ALST_sig),
      n_conc = sum(.data$concordant),
      .groups = "drop"
    )

  cat(sprintf("\n  %s — ALST by quadrant:\n", phenotype_label))
  print(as.data.frame(quad_summary))

  label_df <- df %>%
    dplyr::filter(.data$concordant | (.data$ALST_FDR < 0.001)) %>%
    arrange(desc(.data$concordant), .data$ALST_p) %>%
    group_by(.data$quadrant_detail) %>%
    slice_head(n = 5) %>%
    ungroup()

  forced <- df %>% dplyr::filter(.data$code %in% QUAD_HIGHLIGHT_GENES)
  label_df <- dplyr::bind_rows(label_df, forced) %>%
    dplyr::distinct(.data$code, .keep_all = TRUE)

  x_tick_labs <- c(
    "Persistent\n(-obs/-trial)",
    "Reversion\n(+obs/-trial)",
    "Reversion\n(-obs/+trial)",
    "Persistent\n(+obs/+trial)"
  )

  p <- ggplot(df, aes(x = .data$qx, y = .data$ALST_beta, color = .data$quadrant_detail)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40")

  if (use_boxplot) {
    p <- p + geom_boxplot(
      aes(x = .data$qx, y = .data$ALST_beta),
      width = 0.45,
      alpha = 0.15,
      outlier.shape = NA,
      inherit.aes = FALSE,
      show.legend = FALSE
    )
  }

  p <- p +
    geom_point(
      aes(
        x = .data$qxdraw,
        y = .data$ALST_beta,
        shape = .data$highlight,
        size = .data$highlight,
        alpha = .data$highlight
      ),
      show.legend = FALSE
    ) +
    geom_point(
      data = df %>% dplyr::filter(.data$code %in% QUAD_HIGHLIGHT_GENES),
      aes(x = .data$qxdraw, y = .data$ALST_beta),
      inherit.aes = FALSE,
      shape = 21, stroke = 0.85, color = "black", fill = NA, size = 3.55, alpha = 1
    ) +
    scale_shape_manual(values = c("Other" = 16, "Rev-MR Concordant" = 15)) +
    scale_size_manual(values = c("Other" = 1.5, "Rev-MR Concordant" = 3)) +
    scale_alpha_manual(values = c("Other" = 0.3, "Rev-MR Concordant" = 0.9)) +
    geom_text_repel(
      data = label_df,
      aes(x = .data$qxdraw, y = .data$ALST_beta, label = .data$code),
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
      "%s. ALST vs %s concordance quadrants",
      panel_letter, phenotype_label
    )) +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      panel.grid.minor = element_blank()
    )

  p
}

p_bmi <- make_alst_quadrant_plot(bmi_alst, "BMI / STEP 1", "B", use_boxplot = FALSE)
p_hba1c <- make_alst_quadrant_plot(hba1c_alst, "HbA1c / STEP 2", "C", use_boxplot = FALSE)

combined <- p_volcano / p_bmi / p_hba1c + plot_layout(heights = c(1, 1, 1))

ggsave(
  file.path(outdir, "Fig_ALST_Quadrant_Stacked.pdf"),
  combined,
  width = 10.25,
  height = 18.5,
  dpi = 300,
  device = cairo_pdf
)
ggsave(
  file.path(outdir, "Fig_ALST_Quadrant_Stacked.png"),
  combined,
  width = 10.25,
  height = 18.5,
  dpi = 300
)

cat("\nSaved: Fig_ALST_Quadrant_Stacked.pdf / .png\n")
