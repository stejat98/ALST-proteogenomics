#!/usr/bin/env Rscript
# Nature Medicine–style volcano: ALST (appendicular lean soft tissue) PWAS,
# using completed validated-panel results (adjust_all_glycemic_group_adj_BMI).



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
})

cat("=== ALST PWAS volcano (NM style) ===\n")

RESULTS_CSV <- Sys.getenv(
  "ALST_PWAS_RESULTS",
  file.path(PEWAS_DIR, "ALST_linear_regression_proteomic_glm_results_adjust_all_glycemic_group_adj_BMI.csv")
)
CODING143 <- Sys.getenv(
  "OLINK_CODING143",
  CODING143
)
outdir <- Sys.getenv("ALST_VOLCANO_OUTDIR", FIGURES_DIR)

stopifnot(file.exists(RESULTS_CSV), file.exists(CODING143))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Biologically informative labels (only drawn if present and nominally significant).
LANDMARK_GENES <- c(
  "IGF1", "IGFBP1", "IGFBP2", "IGFBP3", "GHR", "GH1", "GDF15", "MSTN",
  "ACAN", "TNFRSF11B", "C1QTNF1", "ANGPTL3", "ANGPTL8", "LEP", "CRP",
  "GDF8", "SOST", "FGF21", "FST", "PLIN1"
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

raw <- read.csv(RESULTS_CSV, check.names = FALSE)
prot <- raw %>%
  filter(grepl("scale(protein_x", .data$term, fixed = TRUE)) %>%
  mutate(
    olink_idx = sub("^protein_x\\.", "", .data$Exposure),
    neg_log10p = -log10(pmax(.data$p.value, .1e-300))
  )

stopifnot(nrow(prot) > 0L, !anyDuplicated(prot$Exposure))

coding143 <- read.delim(CODING143, stringsAsFactors = FALSE, quote = "")
if (!all(c("coding", "meaning") %in% names(coding143))) {
  stop("coding143.tsv must have columns coding, meaning")
}
coding143 <- coding143 %>%
  mutate(
    gene = sub(";.*", "", .data$meaning),
    olink_idx = as.character(.data$coding)
  ) %>%
  dplyr::select(olink_idx, gene)

prot <- prot %>%
  left_join(coding143, by = "olink_idx") %>%
  mutate(
    gene = ifelse(is.na(.data$gene) | .data$gene == "",
      paste0("idx.", .data$olink_idx),
      .data$gene
    )
  )

prot$FDR <- p.adjust(prot$p.value, method = "BH")
n_test <- nrow(prot)
bonf_p <- 0.05 / n_test
bonf_line <- -log10(bonf_p)

prot <- prot %>%
  mutate(
    sig = ifelse(.data$FDR < 0.05, "FDR < 0.05", "NS"),
    direction = ifelse(.data$estimate > 0, "Positive", "Negative")
  )

top_n_label <- 35L
label_top <- prot %>%
  arrange(.data$p.value) %>%
  slice_head(n = top_n_label)

label_land <- prot %>%
  filter(.data$gene %in% LANDMARK_GENES, .data$p.value < 0.05)

label_volcano <- bind_rows(label_top, label_land) %>%
  distinct(.data$gene, .keep_all = TRUE)

cat("Proteins tested:", n_test, "\n")
cat("FDR < 0.05:", sum(prot$FDR < 0.05), "\n")
cat("Labelled genes:", nrow(label_volcano), "\n")

# FDR-significant coloring (ALST): steelblue = beta>0 (higher protein, higher ALST);
# firebrick = beta<0 (higher protein, lower ALST). Opposite valence vs CAD volcano.
p <- ggplot(prot, aes(x = .data$estimate, y = .data$neg_log10p)) +
  geom_point(
    data = prot %>% filter(.data$sig == "NS"),
    color = "grey70", size = 1.35, alpha = 0.45
  ) +
  geom_point(
    data = prot %>% filter(.data$sig == "FDR < 0.05", .data$estimate > 0),
    color = "steelblue", size = 1.85, alpha = 0.78
  ) +
  geom_point(
    data = prot %>% filter(.data$sig == "FDR < 0.05", .data$estimate < 0),
    color = "firebrick", size = 1.85, alpha = 0.78
  ) +
  geom_point(
    data = prot %>% filter(.data$gene %in% LANDMARK_GENES, .data$p.value < 0.05),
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
  theme(
    panel.grid.minor = element_blank()
  )

out_pdf <- file.path(outdir, "Fig_ALST_PWAS_volcano_NM.pdf")
out_png <- file.path(outdir, "Fig_ALST_PWAS_volcano_NM.png")

ggsave(out_pdf, p, width = 7.2, height = 6.2, device = cairo_pdf)
ggsave(out_png, p, width = 7.2, height = 6.2, dpi = 400)

cat("Wrote:\n ", out_pdf, "\n ", out_png, "\n", sep = "")
invisible(NULL)
