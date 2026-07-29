#!/usr/bin/env Rscript
# ============================================================================
# ALST manuscript — PheWAS-MR safety/benefit figures for ITIH3 and HYAL1
# ----------------------------------------------------------------------------
# Nature Medicine-caliber styling, consistent with generate_figures_nm.R.
# All values are read directly from the existing PheWAS-MR scans
# (phewas_output_v2/); no numbers are altered or invented. PROC is not
# included because no PROC PheWAS-MR scan exists on disk.
#
#   Extended Data Fig. 1  ITIH3 PheWAS-MR Manhattan (deCODE + UKB-PPP, stacked)
#   Extended Data Fig. 2  HYAL1 PheWAS-MR Manhattan (deCODE + UKB-PPP, stacked)
#   Extended Data Fig. 3  Predicted clinical effects forest (ITIH3 & HYAL1)
#   Extended Data Fig. 4  PROC PheWAS-MR Manhattan (deCODE + UKB-PPP, stacked)
#
# Outputs: vector PDF + 400 dpi PNG into alst_paper/figures/
# ============================================================================



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

PHE     <- file.path(RESULTS_DIR, "phewas")
OUT     <- FIGURES_DIR
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

source(file.path(ALST_REPO, "figures/scripts/nm_theme.R"))
set.seed(42)

save_fig <- function(plot, stem, width, height) {
  ggsave(file.path(OUT, paste0(stem, ".pdf")), plot,
         width = width, height = height, units = "in", device = cairo_pdf)
  ggsave(file.path(OUT, paste0(stem, ".png")), plot,
         width = width, height = height, units = "in", dpi = 400)
  cat("  saved", stem, "(pdf + png)\n")
}

# ---- Phenotype-category aesthetics (colour-blind-safe, shared) -------------
CAT_ORDER <- c("Neuropsychiatric", "Vascular", "Metabolic", "Renal", "Hepatic",
               "Respiratory", "Inflammatory", "Cancer", "Coagulation",
               "Endocrine", "Bone", "Joint", "Body_composition", "Other")
CAT_LABELS <- setNames(gsub("_", " ", CAT_ORDER), CAT_ORDER)
CAT_PAL <- c(
  Neuropsychiatric = "#7570B3", Vascular = "#D95F02", Metabolic = "#1B9E77",
  Renal = "#E7298A", Hepatic = "#66A61E", Respiratory = "#E6AB02",
  Inflammatory = "#A6761D", Cancer = "#E41A1C", Coagulation = "#377EB8",
  Endocrine = "#984EA3", Bone = "#FF7F00", Joint = "#4DAF4A",
  Body_composition = "#A65628", Other = "#9AA0A6"
)

clean_trait <- function(x) {
  x <- gsub("\\s*\\(UKB data field \\d+\\)", "", x)
  x <- gsub("\\s*\\|\\|.*$", "", x)
  x <- trimws(x)
  x <- paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
  ifelse(nchar(x) > 46, paste0(substr(x, 1, 43), "..."), x)
}

# Self-measurement traits to drop (cis-pQTL predicting its own protein level is
# not an informative clinical outcome and dominates the y-axis scale).
SELF_TRAIT_REGEX <- list(
  ITIH3 = "(?i)inter.?alpha.?trypsin inhibitor heavy chain h3|\\bITIH3\\b",
  HYAL1 = "(?i)hyaluronidase.?1\\b|\\bHYAL1\\b",
  PROC  = "(?i)vitamin k.dependent protein c|protein c measurement|\\bPROC\\b"
)

# ============================================================================
# Manhattan panel builder
# ============================================================================
manhattan_panel <- function(csv_path, gene_sym, tier, n_label = 12, show_x = TRUE) {
  dt <- fread(csv_path)
  dt <- dt[!is.na(mr_p) & mr_p > 0]
  dt[, neglog10p := -log10(mr_p)]
  self_rx <- SELF_TRAIT_REGEX[[gene_sym]]
  if (!is.null(self_rx)) {
    dt <- dt[!grepl(self_rx, trait, perl = TRUE)]  # drop self-protein (match raw trait)
  }
  dt[, trait_clean := clean_trait(trait)]

  cats_present <- intersect(CAT_ORDER, unique(dt$trait_category))
  dt[, trait_category := factor(trait_category, levels = cats_present)]
  dt <- dt[order(trait_category, mr_p)]
  dt[, x_idx := seq_len(.N)]

  bonf   <- dt$bonf_threshold[1]
  bonf_y <- -log10(bonf)
  ymax   <- max(dt$neglog10p)

  cat_breaks <- dt[, .(mid = median(x_idx)), by = trait_category]

  dt_sig <- dt[neglog10p > bonf_y][order(mr_p)]
  dt_sig[, dup := duplicated(trait_clean)]
  dt_label <- dt_sig[dup == FALSE][seq_len(min(n_label, .N))]

  panel_label <- if (grepl("ukb", tolower(tier)))
    "Single-variant cis-MR (UKB-PPP Olink)" else
    "Multi-instrument cis-MR (deCODE SomaScan)"
  n_sig <- nrow(dt[neglog10p > bonf_y])

  pal <- CAT_PAL[cats_present]

  p <- ggplot(dt, aes(x_idx, neglog10p, colour = trait_category)) +
    geom_hline(yintercept = bonf_y, linetype = "dashed",
               colour = NM_PAL[["step2"]], linewidth = 0.4) +
    geom_point(size = 1.2, alpha = 0.8, shape = 16) +
    geom_text_repel(
      data = dt_label, aes(label = trait_clean),
      size = 2.3, fontface = "italic", colour = "grey20",
      segment.colour = "grey55", segment.size = 0.25, segment.alpha = 0.7,
      max.overlaps = Inf, nudge_y = ymax * 0.06, box.padding = 0.45,
      point.padding = 0.3, min.segment.length = 0, force = 3,
      direction = "both", seed = 42, max.time = 2
    ) +
    scale_colour_manual(values = pal, labels = CAT_LABELS[cats_present],
                        name = "Phenotype domain",
                        guide = guide_legend(override.aes = list(size = 2.4, alpha = 1),
                                             ncol = 1)) +
    scale_x_continuous(expand = expansion(mult = 0.02)) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.10))) +
    annotate("text", x = max(dt$x_idx) * 0.99, y = bonf_y, vjust = -0.6,
             label = sprintf("Bonferroni P = %.1e", bonf), hjust = 1,
             colour = NM_PAL[["step2"]], size = 2.2) +
    labs(
      title = panel_label,
      subtitle = sprintf("%s outcomes \u00b7 %d Bonferroni-significant",
                         format(nrow(dt), big.mark = ","), n_sig),
      x = if (show_x) "UK Biobank phenotypes, ordered and coloured by domain" else NULL,
      y = expression(-log[10] * "(" * italic(P) * ")")
    ) +
    theme_nm(base_size = 8) +
    theme(
      panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.3),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      legend.position = "right",
      legend.justification = "top"
    )
  p
}

build_manhattan_figure <- function(gene, stem) {
  cat(stem, "\n")
  dec <- file.path(PHE, gene, paste0(gene, "_mr_decode_full.csv"))
  ukb <- file.path(PHE, gene, paste0(gene, "_mr_ukb_ppp_full.csv"))
  p_dec <- manhattan_panel(dec, gene, "deCODE", show_x = FALSE)
  p_ukb <- manhattan_panel(ukb, gene, "UKB-PPP", show_x = TRUE)

  fig <- (p_dec / p_ukb) +
    plot_layout(guides = "collect") +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(face = "bold", size = 12),
          legend.position = "right")
  save_fig(fig, stem, width = 9.5, height = 8)
}

build_manhattan_figure("ITIH3", "ExtendedDataFig1_ITIH3_phewas_manhattan")
build_manhattan_figure("HYAL1", "ExtendedDataFig2_HYAL1_phewas_manhattan")
build_manhattan_figure("PROC",  "ExtendedDataFig4_PROC_phewas_manhattan")

# ============================================================================
# FIGURE P3 — predicted clinical effects forest (safety vs benefit)
# ============================================================================
cat("Extended Data Fig. 3: ITIH3 & HYAL1 safety/benefit forest\n")

fs <- fread(file.path(PHE, "forest_safety_benefits_source_data.csv"))

# ----------------------------------------------------------------------------
# DIRECTIONALITY (read carefully — this was previously confusing).
#
# In the source scan, mr_beta is the effect of a 1-SD *INCREASE* in protein on
# the outcome (phewas_safety_scan_v2.R: "MR_beta = per 1-SD increase in
# protein"). The therapeutic hypothesis is to *LOWER* ITIH3 / HYAL1, so the
# clinically relevant quantity is the effect of *lowering* the protein, which
# is the sign-flipped estimate. We therefore plot the LOWERING-direction effect
# so the axis matches the figure's "lowering" framing. CI bounds are flipped
# accordingly (negating reverses lo/hi).
#
# "Potential benefit" vs "Safety concern" is a curated *clinical* judgement of
# whether the resulting change is desirable, and is NOT simply the sign of the
# estimate (e.g. lowering ITIH3 raises haemoglobin = benefit, and lowers hip OA
# = benefit — opposite raw signs, both desirable). So we use signal as the
# panel grouping (its own header) rather than splitting at x = 0, which is what
# made the old version look self-contradictory.
# ----------------------------------------------------------------------------
fs[, lower_beta  := -mr_beta]
fs[, lower_ci_lo := -mr_ci_hi]
fs[, lower_ci_hi := -mr_ci_lo]

fs[, gene := factor(gene, levels = c("ITIH3", "HYAL1"))]
fs[, signal := factor(signal, levels = c("Potential benefit", "Safety concern"))]

# Order rows within each gene x signal block by magnitude of the lowering effect
setorder(fs, gene, signal, lower_beta)
fs[, row := .I]
fs[, ylab := factor(row, levels = row, labels = trait_label)]

sig_col <- c("Potential benefit" = NM_PAL[["decode"]],
             "Safety concern"    = NM_PAL[["step2"]])

figP3 <- ggplot(fs, aes(lower_beta, ylab, colour = signal)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.35) +
  geom_errorbarh(aes(xmin = lower_ci_lo, xmax = lower_ci_hi), height = 0.32, linewidth = 0.5) +
  geom_point(size = 2.1) +
  facet_grid(gene ~ signal, scales = "free_y", space = "free_y", switch = "y") +
  scale_colour_manual(values = sig_col, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0.06, 0.06))) +
  labs(
    x = expression("Effect of lowering protein on outcome, " * beta * " (per 1-SD decrease)"),
    y = NULL
  ) +
  theme_nm(base_size = 8) +
  theme(
    strip.placement = "outside",
    strip.text.y.left = element_text(face = "bold", angle = 0, size = 10),
    strip.text.x = element_text(face = "bold", size = 9),
    panel.spacing.x = unit(1.0, "lines"),
    panel.spacing.y = unit(0.6, "lines"),
    panel.grid.major.x = element_line(colour = "grey93", linewidth = 0.3),
    axis.text.y = element_text(size = 7)
  )

save_fig(figP3, "ExtendedDataFig3_ITIH3_HYAL1_safety_benefit_forest", width = 9.5, height = 8)

cat("\nPheWAS figures regenerated in", OUT, "\n")

# ============================================================================
# Extended Data Figure captions (for pasting into the manuscript).
# Printed to screen only; captions are not rendered onto the figures.
# ============================================================================
ed_captions <- c(
  paste0(
    "Extended Data Fig. 1 \u2014 ITIH3 phenome-wide cis-Mendelian randomisation across UK Biobank ",
    "outcomes. Two-sample cis-MR estimates for genetically-predicted ITIH3 against UK Biobank ",
    "phenotypes, shown as a Manhattan plot of \u2212log10(P). (a) Multi-instrument inverse-variance ",
    "weighted cis-MR using deCODE (SomaScan) instruments; (b) single-variant Wald-ratio cis-MR ",
    "using UKB-PPP (Olink) instruments. Points are coloured by phenotype domain; the dashed line ",
    "marks the Bonferroni significance threshold and the top hits are labelled. The self-protein ",
    "measurement is excluded."),
  paste0(
    "Extended Data Fig. 2 \u2014 HYAL1 phenome-wide cis-Mendelian randomisation across UK Biobank ",
    "outcomes. Two-sample cis-MR estimates for genetically-predicted HYAL1 against UK Biobank ",
    "phenotypes, shown as a Manhattan plot of \u2212log10(P). (a) Multi-instrument inverse-variance ",
    "weighted cis-MR using deCODE (SomaScan) instruments; (b) single-variant Wald-ratio cis-MR ",
    "using UKB-PPP (Olink) instruments. Points are coloured by phenotype domain; the dashed line ",
    "marks the Bonferroni significance threshold and the top hits are labelled. The self-protein ",
    "measurement is excluded."),
  paste0(
    "Extended Data Fig. 3 \u2014 Predicted clinical effects of pharmacologically lowering ITIH3 and ",
    "HYAL1. Genetically-anchored cis-MR (deCODE); Bonferroni-significant outcomes; points are ",
    "\u03b2 \u00b1 95% CI. Effect of a 1-SD decrease in protein; left panels = therapeutically desirable ",
    "changes, right panels = adverse changes."),
  paste0(
    "Extended Data Fig. 4 \u2014 PROC phenome-wide cis-Mendelian randomisation across UK Biobank ",
    "outcomes. Two-sample cis-MR estimates for genetically-predicted PROC against UK Biobank ",
    "phenotypes, shown as a Manhattan plot of \u2212log10(P). (a) Multi-instrument inverse-variance ",
    "weighted cis-MR using deCODE (SomaScan) instruments; (b) single-variant Wald-ratio cis-MR ",
    "using UKB-PPP (Olink) instruments. Points are coloured by phenotype domain; the dashed line ",
    "marks the Bonferroni significance threshold and the top hits are labelled. The self-protein ",
    "measurement is excluded.")
)

cat("\n=========== Extended Data Figure captions (paste into manuscript) ===========\n")
for (cap in ed_captions) cat("\n", cap, "\n", sep = "")
cat("\n=============================================================================\n")
