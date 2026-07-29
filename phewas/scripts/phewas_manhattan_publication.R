#!/usr/bin/env Rscript
# Publication-quality PheWAS Manhattan plots for ITIH3 and HYAL1.
# Two panels per protein: (A) single-variant MR (UKB-PPP) and (B) PheWAS-MR (deCODE).
# Labels only the top phenotypes (most significant per unique trait name).



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

OUT_DIR <- file.path(RESULTS_DIR, "phewas")

# ─── Category aesthetics ────────────────────────────────────────────────────

CAT_ORDER <- c(
  "Neuropsychiatric", "Vascular", "Metabolic", "Renal", "Hepatic",
  "Respiratory", "Inflammatory", "Cancer", "Coagulation", "Endocrine",
  "Bone", "Joint", "Body_composition", "Other"
)

CAT_LABELS <- c(
  "Neuropsychiatric", "Vascular", "Metabolic", "Renal", "Hepatic",
  "Respiratory", "Inflammatory", "Cancer", "Coagulation", "Endocrine",
  "Bone", "Joint", "Body composition", "Other"
)
names(CAT_LABELS) <- CAT_ORDER

CAT_PALETTE <- c(
  Neuropsychiatric = "#7570B3",
  Vascular         = "#D95F02",
  Metabolic        = "#1B9E77",
  Renal            = "#E7298A",
  Hepatic          = "#66A61E",
  Respiratory      = "#E6AB02",
  Inflammatory     = "#A6761D",
  Cancer           = "#E41A1C",
  Coagulation      = "#377EB8",
  Endocrine        = "#984EA3",
  Bone             = "#FF7F00",
  Joint            = "#4DAF4A",
  Body_composition = "#A65628",
  Other            = "#999999"
)

# ─── Trait name cleaning ─────────────────────────────────────────────────────

clean_trait <- function(x) {
  x <- gsub("\\s*\\(UKB data field \\d+\\)", "", x)
  x <- gsub("\\s*\\|\\|.*$", "", x)
  x <- trimws(x)
  # Title-case first letter
  x <- paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
  # Truncate very long names
  ifelse(nchar(x) > 50, paste0(substr(x, 1, 47), "..."), x)
}

# ─── Core plot function ──────────────────────────────────────────────────────

make_phewas_manhattan <- function(csv_path, gene, tier_name, n_label = 15) {
  dt <- fread(csv_path)
  dt <- dt[!is.na(mr_p) & mr_p > 0]
  if (nrow(dt) < 5) {
    cat("  Skipping", gene, tier_name, "- too few results\n")
    return(invisible(NULL))
  }

  dt[, neglog10p := -log10(mr_p)]
  dt[, trait_clean := clean_trait(trait)]

  # Remove self-protein measurement hits (not informative for safety)
  self_patterns <- paste0("(?i)", gene)
  dt <- dt[!grepl(self_patterns, trait_clean, perl = TRUE)]

  # Ensure categories are ordered
  cats_present <- intersect(CAT_ORDER, unique(dt$trait_category))
  dt[, trait_category := factor(trait_category, levels = cats_present)]
  dt <- dt[order(trait_category, mr_p)]
  dt[, x_idx := seq_len(.N)]

  bonf <- dt$bonf_threshold[1]
  bonf_y <- -log10(bonf)

  # Cap extreme outliers for visual clarity (keep actual value for labeling)
  cap_val <- max(dt$neglog10p) * 1.02
  dt[, neglog10p_plot := neglog10p]

  # Category midpoints for x-axis
  cat_breaks <- dt[, .(mid = median(x_idx), n = .N), by = trait_category]

  # Select top hits to label: most significant per unique clean trait name,
  # then pick the top n_label across all categories
  dt_sig <- dt[neglog10p > bonf_y]
  if (nrow(dt_sig) > 0) {
    dt_sig <- dt_sig[order(mr_p)]
    dt_sig[, dup := duplicated(trait_clean)]
    dt_label <- dt_sig[dup == FALSE][seq_len(min(n_label, .N))]
  } else {
    dt_label <- dt[0]
  }

  # Determine subtitle method text
  methods_used <- unique(dt$method)
  if (any(grepl("IVW", methods_used))) {
    method_txt <- "IVW / Wald ratio"
  } else {
    method_txt <- "Wald ratio (single variant)"
  }

  # Tier display name
  if (grepl("ukb", tolower(tier_name))) {
    panel_label <- "Single-variant MR (UKB-PPP Olink)"
  } else {
    panel_label <- "Multi-instrument MR (deCODE SomaScan)"
  }

  # Number of outcomes and instruments
  n_outcomes <- nrow(dt)
  n_sig <- nrow(dt[neglog10p > bonf_y])

  # Build palette for present categories only
  pal <- CAT_PALETTE[cats_present]

  p <- ggplot(dt, aes(x = x_idx, y = neglog10p_plot, colour = trait_category)) +
    geom_hline(yintercept = bonf_y, linetype = "dashed", colour = "#B22222",
               linewidth = 0.4) +
    geom_point(size = 1.4, alpha = 0.75, shape = 16) +
    geom_text_repel(
      data = dt_label,
      aes(label = trait_clean),
      size = 2.6,
      fontface = "italic",
      colour = "grey20",
      segment.colour = "grey50",
      segment.size = 0.3,
      segment.alpha = 0.6,
      max.overlaps = 30,
      nudge_y = cap_val * 0.05,
      box.padding = 0.4,
      point.padding = 0.3,
      min.segment.length = 0.2,
      force = 2,
      force_pull = 0.5,
      direction = "both",
      seed = 42
    ) +
    scale_colour_manual(
      values = pal,
      labels = CAT_LABELS[cats_present],
      name = NULL,
      guide = guide_legend(
        override.aes = list(size = 2.5, alpha = 1),
        ncol = 1
      )
    ) +
    scale_x_continuous(
      breaks = cat_breaks$mid,
      labels = CAT_LABELS[as.character(cat_breaks$trait_category)],
      expand = expansion(mult = c(0.02, 0.02))
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
    annotate("text",
      x = max(dt$x_idx) * 0.98,
      y = bonf_y + cap_val * 0.02,
      label = sprintf("Bonferroni (P = %.1e)", bonf),
      hjust = 1, colour = "#B22222", size = 2.5, fontface = "plain"
    ) +
    labs(
      title = sprintf("%s \u2014 %s", gene, panel_label),
      subtitle = sprintf(
        "%s outcomes tested | %s Bonferroni-significant | Method: %s",
        format(n_outcomes, big.mark = ","), n_sig, method_txt
      ),
      x = NULL,
      y = expression(-log[10](italic(P)))
    ) +
    theme_classic(base_size = 10) +
    theme(
      plot.title       = element_text(size = 11, face = "bold", margin = margin(b = 2)),
      plot.subtitle    = element_text(size = 8, colour = "grey40", margin = margin(b = 6)),
      plot.margin      = margin(t = 10, r = 8, b = 6, l = 8),
      axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1, size = 7.5),
      axis.text.y      = element_text(size = 8),
      axis.title.y     = element_text(size = 9, margin = margin(r = 4)),
      axis.line        = element_line(linewidth = 0.3, colour = "grey30"),
      axis.ticks       = element_line(linewidth = 0.3, colour = "grey30"),
      legend.text      = element_text(size = 7.5),
      legend.key.size  = unit(0.35, "cm"),
      legend.spacing.y = unit(0.1, "cm"),
      legend.position  = "right",
      legend.justification = "top",
      legend.margin    = margin(t = 0, l = 2),
      panel.grid.major.y = element_line(linewidth = 0.15, colour = "grey90"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank()
    )

  return(p)
}

# ─── Generate all four plots ─────────────────────────────────────────────────

proteins <- list(
  ITIH3 = list(
    ukb = file.path(OUT_DIR, "ITIH3", "ITIH3_mr_ukb_ppp_full.csv"),
    dec = file.path(OUT_DIR, "ITIH3", "ITIH3_mr_decode_full.csv")
  ),
  HYAL1 = list(
    ukb = file.path(OUT_DIR, "HYAL1", "HYAL1_mr_ukb_ppp_full.csv"),
    dec = file.path(OUT_DIR, "HYAL1", "HYAL1_mr_decode_full.csv")
  )
)

for (gene in names(proteins)) {
  cat("\n=== Generating plots for", gene, "===\n")
  prot <- proteins[[gene]]
  prot_dir <- file.path(OUT_DIR, gene)

  p_ukb <- make_phewas_manhattan(prot$ukb, gene, "UKB-PPP", n_label = 15)
  p_dec <- make_phewas_manhattan(prot$dec, gene, "deCODE",  n_label = 15)

  for (info in list(
    list(p = p_ukb, tag = "ukb_ppp"),
    list(p = p_dec, tag = "decode")
  )) {
    if (is.null(info$p)) next
    fname <- paste0(gene, "_phewas_mr_", info$tag)

    ggsave(file.path(prot_dir, paste0(fname, ".pdf")),
           info$p, width = 10, height = 5.5, dpi = 300, device = cairo_pdf)
    cat("  Saved:", paste0(fname, ".pdf"), "\n")

    ggsave(file.path(prot_dir, paste0(fname, ".png")),
           info$p, width = 10, height = 5.5, dpi = 300, type = "cairo")
    cat("  Saved:", paste0(fname, ".png"), "\n")
  }
}

cat("\n=== All plots complete ===\n")
