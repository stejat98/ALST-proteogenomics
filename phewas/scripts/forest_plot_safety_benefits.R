#!/usr/bin/env Rscript
# Forest plot: Safety signals and potential benefits of ITIH3/HYAL1 modulation.
# Uses Bonferroni-significant results from both deCODE (multi-instrument IVW)
# and UKB-PPP (single-variant Wald ratio) tiers.
# Two panels: (A) Safety concerns, (B) Potential benefits — faceted by protein.



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

OUT_DIR <- file.path(RESULTS_DIR, "phewas")

# ─── Load and prepare data ───────────────────────────────────────────────────

load_top_hits <- function(csv_path, gene, tier) {
  dt <- fread(csv_path)
  dt <- dt[mr_p > 0 & !is.na(mr_p)]
  dt[, trait_clean := gsub("\\s*\\(UKB data field \\d+\\)", "", trait)]
  dt[, trait_clean := trimws(trait_clean)]
  dt[, trait_clean := paste0(toupper(substr(trait_clean, 1, 1)),
                             substr(trait_clean, 2, nchar(trait_clean)))]
  # Remove self-protein measurements
  dt <- dt[!grepl(gene, trait_clean, ignore.case = TRUE)]
  # Remove non-informative body impedance measures
  dt <- dt[!grepl("Impedance of", trait_clean, ignore.case = TRUE)]
  # Deduplicate by trait name: keep most significant
  dt <- dt[order(mr_p)]
  dt <- dt[!duplicated(tolower(trait_clean))]
  dt[, gene := gene]
  dt[, tier := tier]
  dt[, bonf_sig := mr_p < bonf_threshold]
  dt
}

itih3_dec <- load_top_hits(file.path(OUT_DIR, "ITIH3/ITIH3_mr_decode_full.csv"), "ITIH3", "deCODE")
itih3_ukb <- load_top_hits(file.path(OUT_DIR, "ITIH3/ITIH3_mr_ukb_ppp_full.csv"), "ITIH3", "UKB-PPP")
hyal1_dec <- load_top_hits(file.path(OUT_DIR, "HYAL1/HYAL1_mr_decode_full.csv"), "HYAL1", "deCODE")
hyal1_ukb <- load_top_hits(file.path(OUT_DIR, "HYAL1/HYAL1_mr_ukb_ppp_full.csv"), "HYAL1", "UKB-PPP")

# ─── Curate key clinical phenotypes ─────────────────────────────────────────
# Select clinically relevant, non-redundant phenotypes from the significant hits.
# Interpretation: positive beta = protein-increasing allele raises disease risk.
# For a drug that LOWERS the protein, safety signals are traits where beta < 0
# (lowering protein = lowering a beneficial trait OR raising a disease risk
# depending on direction). We show the raw effect and let the reader interpret.
#
# We use deCODE as primary (multi-instrument) and fall back to UKB-PPP for
# traits only available there.

select_phenotypes <- function(dec_dt, ukb_dt, gene) {
  # Combine, preferring deCODE
  all_sig <- rbind(
    dec_dt[bonf_sig == TRUE, .(gene, tier, trait_clean, trait_category,
                               mr_beta, mr_se, mr_ci_lo, mr_ci_hi, mr_p, method)],
    ukb_dt[bonf_sig == TRUE, .(gene, tier, trait_clean, trait_category,
                               mr_beta, mr_se, mr_ci_lo, mr_ci_hi, mr_p, method)]
  )
  # Deduplicate: prefer deCODE
  all_sig <- all_sig[order(trait_clean, factor(tier, levels = c("deCODE", "UKB-PPP")))]
  all_sig <- all_sig[!duplicated(tolower(trait_clean))]
  all_sig
}

itih3_all <- select_phenotypes(itih3_dec, itih3_ukb, "ITIH3")
hyal1_all <- select_phenotypes(hyal1_dec, hyal1_ukb, "HYAL1")

# ─── Manually curate clinically meaningful non-redundant traits ──────────────
# Pick key disease/clinical traits that are not just blood cell indices

# Classification logic for a drug that LOWERS the target protein:
#   beta > 0 means higher protein → higher trait/risk
#     → lowering protein DECREASES that trait/risk → BENEFIT (for harmful traits)
#     → lowering protein DECREASES that trait/risk → SAFETY CONCERN (for beneficial traits like height)
#   beta < 0 means higher protein → lower trait/risk
#     → lowering protein INCREASES that trait/risk → SAFETY CONCERN (for harmful traits like SCZ)
#     → lowering protein INCREASES that trait/risk → BENEFIT (for harmful traits we want less of, like urate)
#
# ITIH3: beta_SCZ   = -0.13 → higher ITIH3 protects from SCZ → lowering = SCZ risk ↑ = SAFETY
#         beta_haem = -0.05 → higher ITIH3 protects from haemorrhoids → lowering = risk ↑ = SAFETY
#         beta_OA   = +0.16 → higher ITIH3 raises hip OA → lowering = OA risk ↓ = BENEFIT
#
# HYAL1: beta_IBD  = -0.56 → higher HYAL1 protects from IBD → lowering = IBD risk ↑ = SAFETY
#         beta_BMD = +0.07 → higher HYAL1 raises heel BMD → lowering = BMD ↓ (fracture risk) = SAFETY
#         beta_fat = +0.06 → higher HYAL1 raises body fat % → lowering = fat ↓ = BENEFIT
#         beta_lean= -0.08 → higher HYAL1 lowers lean mass → lowering = lean mass ↑ = BENEFIT

# Retain only clinically interpretable disease/phenotype outcomes. Blood-cell
# indices, anthropometrics (BMI/height), eGFR and urate are dropped as
# non-actionable / redundant. Each remaining trait is assigned to safety vs
# benefit by the LOWERING-frame rule (lower_beta = -mr_beta; positive = trait
# or disease risk INCREASES when the protein is lowered):
#   - desirable change (e.g. less hip OA, more lean mass) -> Potential benefit
#   - undesirable change (e.g. more SCZ risk, less bone density) -> Safety concern
itih3_safety_traits <- c(
  "Schizophrenia",
  "Nervous feelings",
  "Worry",
  "Neuroticism score",
  "Haemorrhoidal disease"   # mr_beta<0 -> lowering ITIH3 raises haemorrhoid risk
)

itih3_benefit_traits <- c(
  "Osteoarthritis (hip)"     # mr_beta>0 -> lowering ITIH3 reduces hip OA risk
)

hyal1_safety_traits <- c(
  "Inflammatory bowel disease",
  "Crohn's disease",
  "Ulcerative colitis",
  "Heel bone mineral density" # mr_beta>0 -> lowering HYAL1 lowers BMD (fracture risk)
)

hyal1_benefit_traits <- c(
  "Body fat percentage",      # mr_beta>0 -> lowering HYAL1 reduces body fat %
  "Appendicular lean mass"    # mr_beta<0 -> lowering HYAL1 raises lean mass
)

# ─── Extract and assemble ────────────────────────────────────────────────────

extract_for_forest <- function(all_dt, traits, signal_type) {
  dt <- all_dt[tolower(trait_clean) %in% tolower(traits)]
  if (nrow(dt) == 0) return(NULL)
  dt[, signal := signal_type]
  dt
}

forest_data <- rbindlist(list(
  extract_for_forest(itih3_all, itih3_safety_traits, "Safety concern"),
  extract_for_forest(itih3_all, itih3_benefit_traits, "Potential benefit"),
  extract_for_forest(hyal1_all, hyal1_safety_traits, "Safety concern"),
  extract_for_forest(hyal1_all, hyal1_benefit_traits, "Potential benefit")
), fill = TRUE)

cat("Forest plot data assembled:", nrow(forest_data), "entries\n")
cat("  ITIH3:", nrow(forest_data[gene == "ITIH3"]), "\n")
cat("  HYAL1:", nrow(forest_data[gene == "HYAL1"]), "\n")

# If some curated traits weren't found, report them
for (g in c("ITIH3", "HYAL1")) {
  expected <- if (g == "ITIH3") c(itih3_safety_traits, itih3_benefit_traits) else c(hyal1_safety_traits, hyal1_benefit_traits)
  found <- forest_data[gene == g, tolower(trait_clean)]
  missing <- expected[!tolower(expected) %in% found]
  if (length(missing) > 0) cat("  Note:", g, "- not found in sig hits:", paste(missing, collapse = "; "), "\n")
}

# ─── Clean up labels ─────────────────────────────────────────────────────────

forest_data[, trait_label := trait_clean]
forest_data[grepl("Estimated glomerular", trait_label), trait_label := "eGFR (creatinine)"]
forest_data[trait_label == "Creatinine levels", trait_label := "Creatinine"]
forest_data[trait_label == "Hemoglobin concentration", trait_label := "Hemoglobin"]
forest_data[trait_label == "Heel bone mineral density", trait_label := "Bone mineral density (heel)"]
forest_data[trait_label == "Appendicular lean mass", trait_label := "Lean mass (appendicular)"]
forest_data[trait_label == "Age at first birth", trait_label := "Age at first birth"]
forest_data[trait_label == "Platelet distribution width", trait_label := "Platelet dist. width"]
forest_data[trait_label == "High light scatter reticulocyte count", trait_label := "Reticulocyte count (HLS)"]
forest_data[trait_label == "Body fat percentage", trait_label := "Body fat %"]

# Order traits within each panel by effect size for visual clarity
forest_data[, gene_label := factor(gene, levels = c("ITIH3", "HYAL1"))]
forest_data[, signal := factor(signal, levels = c("Safety concern", "Potential benefit"))]
forest_data <- forest_data[order(gene_label, signal, mr_beta)]
forest_data[, trait_label := factor(trait_label, levels = unique(trait_label))]

# ─── Significance stars ──────────────────────────────────────────────────────

forest_data[, sig_label := ifelse(mr_p < 5e-8, "***",
                            ifelse(mr_p < 1e-5, "**",
                            ifelse(mr_p < bonf_threshold[1], "*", "")))]

# ─── Build forest plot ───────────────────────────────────────────────────────

signal_colours <- c("Safety concern" = "#D62728", "Potential benefit" = "#2CA02C")

p <- ggplot(forest_data, aes(x = mr_beta, y = trait_label, colour = signal)) +
  geom_vline(xintercept = 0, linetype = "solid", colour = "grey60", linewidth = 0.3) +
  geom_errorbar(aes(xmin = mr_ci_lo, xmax = mr_ci_hi),
                width = 0.25, linewidth = 0.5, alpha = 0.8,
                orientation = "y") +
  geom_point(size = 2.2, shape = 18) +
  facet_grid(gene_label ~ signal, scales = "free", space = "free_y",
             switch = "y") +
  scale_colour_manual(values = signal_colours, guide = "none") +
  labs(
    x = expression(beta ~ "(effect of higher genetically-predicted protein level on outcome)"),
    y = NULL,
    title = "Predicted clinical effects of pharmacologically lowering ITIH3 and HYAL1",
    subtitle = "Mendelian randomization (deCODE IVW / UKB-PPP Wald ratio) | Bonferroni-significant | Safety: lowering protein worsens; Benefit: lowering protein improves"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title         = element_text(size = 11, face = "bold", margin = margin(b = 2)),
    plot.subtitle      = element_text(size = 8, colour = "grey40", margin = margin(b = 8)),
    plot.margin        = margin(t = 10, r = 12, b = 8, l = 8),
    strip.text.x       = element_text(size = 9.5, face = "bold", colour = "grey20"),
    strip.text.y.left  = element_text(size = 9.5, face = "bold", angle = 0, hjust = 1),
    strip.placement    = "outside",
    axis.text.y        = element_text(size = 8, colour = "grey10"),
    axis.text.x        = element_text(size = 8),
    axis.title.x       = element_text(size = 9, margin = margin(t = 6)),
    panel.grid.major.x = element_line(linewidth = 0.15, colour = "grey85"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    panel.spacing.x    = unit(1.2, "cm"),
    panel.spacing.y    = unit(0.8, "cm")
  )

# ─── Save ────────────────────────────────────────────────────────────────────

h <- max(5, nrow(forest_data) * 0.32 + 2)

ggsave(file.path(OUT_DIR, "forest_safety_benefits_ITIH3_HYAL1.pdf"),
       p, width = 10, height = h, dpi = 300, device = cairo_pdf)
cat("Saved: forest_safety_benefits_ITIH3_HYAL1.pdf\n")

ggsave(file.path(OUT_DIR, "forest_safety_benefits_ITIH3_HYAL1.png"),
       p, width = 10, height = h, dpi = 300)
cat("Saved: forest_safety_benefits_ITIH3_HYAL1.png\n")

# ─── Also save source data ───────────────────────────────────────────────────

write.csv(forest_data[, .(gene, signal, trait_label, trait_category, tier,
                          mr_beta, mr_se, mr_ci_lo, mr_ci_hi, mr_p, method)],
          file.path(OUT_DIR, "forest_safety_benefits_source_data.csv"),
          row.names = FALSE)
cat("Saved: forest_safety_benefits_source_data.csv\n")

cat("\n=== Done ===\n")
