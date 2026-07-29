#!/usr/bin/env Rscript
# ============================================================================
# ALST manuscript — Nature Medicine-caliber figures (Figures 1-5 + Supp Fig 1)
# ----------------------------------------------------------------------------
# Aesthetic overhaul ONLY. All numbers are read from / hard-coded from the same
# source files used previously; no values are altered or invented.
#
#   Figure 1  PWAS volcano of ALST (+ STEP quadrant panels)
#   Figure 2  Cross-platform cis-MR concordance (UKB-PPP vs deCODE)
#   Figure 3  Quintuple/quad-concordant convergent-evidence forest
#   Figure 4  PROC: bariatric surgery vs semaglutide
#   Figure 5  MoTrPAC rat endurance-training heatmap (ITIH3, PROC)
#   Supp Fig  Protein correlation heatmap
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
  library(scales)
})

OUT  <- FIGURES_DIR
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

source(file.path(ALST_REPO, "figures/scripts/nm_theme.R"))

set.seed(42)  # deterministic ggrepel layout

# Save helper: vector PDF + high-res PNG, same dimensions.
save_fig <- function(plot, stem, width, height) {
  ggsave(file.path(OUT, paste0(stem, ".pdf")), plot,
         width = width, height = height, units = "in", device = cairo_pdf)
  ggsave(file.path(OUT, paste0(stem, ".png")), plot,
         width = width, height = height, units = "in", dpi = 400)
  cat("  saved", stem, "(pdf + png)\n")
}

# ============================================================================
# Load shared evidence data
# ============================================================================
df <- fread(file.path(RESULTS_DIR, "ALST_master_evidence_table.csv"))
sema_genes   <- fread(file.path(RESULTS_DIR, "SuppTable_sema_aggravated_lean_mass_proteins.csv"))$Gene
triple_genes <- fread(file.path(RESULTS_DIR, "ALST_master_evidence_table_triple_concordant.csv"))$gene
quad_genes   <- fread(file.path(RESULTS_DIR, "ALST_master_evidence_table_quad_concordant.csv"))$gene

quint_genes <- c("PROC", "ITIH3")  # quintuple-concordant key targets

df[, neglog10p := -log10(pmax(pwas_pval, 1e-300))]
bonf_thresh <- -log10(0.05 / nrow(df))

df[, st10_concordant   := pwas_sig == TRUE & st10_sig == TRUE & pwas_dir == st10_dir]
df[, decode_concordant := pwas_sig == TRUE & decode_sig == TRUE & pwas_dir == decode_dir]
df[, both_mr     := st10_concordant & decode_concordant]
df[, st10_only   := st10_concordant & !decode_concordant]
df[, decode_only := decode_concordant & !st10_concordant]
df[, is_triple := gene %in% triple_genes]
df[, is_quad   := gene %in% quad_genes]
df[, is_sema   := gene %in% sema_genes]
df[, is_quint  := gene %in% quint_genes]

# ============================================================================
# FIGURE 1 — PWAS volcano + STEP quadrant panels
# ============================================================================
cat("Figure 1: PWAS volcano + quadrants\n")

df[, cat := "NS"]
df[pwas_bonf < 0.05, cat := "Bonf"]
df[st10_only == TRUE,  cat := "UKB-PPP"]
df[decode_only == TRUE, cat := "deCODE"]
df[both_mr == TRUE,     cat := "Both MR"]
df[is_quad == TRUE,     cat := "Quad"]
cat_levels <- c("NS", "Bonf", "UKB-PPP", "deCODE", "Both MR", "Quad")
df[, cat := factor(cat, levels = cat_levels)]

vol_colour <- c(NS = NM_PAL["grey_ns"], Bonf = NM_PAL["grey_sig"],
                "UKB-PPP" = NM_PAL["ukbppp"], deCODE = NM_PAL["decode"],
                "Both MR" = NM_PAL["both_mr"], Quad = NM_PAL["highlight"])
names(vol_colour) <- cat_levels
vol_shape <- c(NS = 16, Bonf = 16, "UKB-PPP" = 15, deCODE = 15, "Both MR" = 15, Quad = 18)
vol_size  <- c(NS = 0.5, Bonf = 0.7, "UKB-PPP" = 1.6, deCODE = 1.6, "Both MR" = 2.0, Quad = 3.2)

df_sorted <- df[order(cat)]
label_quint <- df_sorted[is_quint == TRUE]
# A modest, well-spaced set of additional triple/both labels (avoid clutter)
label_extra <- df_sorted[both_mr == TRUE & is_quint == FALSE][order(-neglog10p)][1:6]

xrng <- range(df$pwas_beta, na.rm = TRUE)

pA <- ggplot(df_sorted, aes(pwas_beta, neglog10p)) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_hline(yintercept = bonf_thresh, linetype = "dashed",
             colour = "grey55", linewidth = 0.35) +
  geom_point(aes(colour = cat, shape = cat, size = cat), alpha = 0.75, stroke = 0) +
  scale_colour_manual(values = vol_colour, guide = "none") +
  scale_shape_manual(values = vol_shape, guide = "none") +
  scale_size_manual(values = vol_size, guide = "none") +
  geom_text_repel(
    data = label_extra, aes(label = gene), size = 2.3, colour = "grey25",
    segment.size = 0.25, segment.color = "grey60", min.segment.length = 0,
    box.padding = 0.5, point.padding = 0.3, max.overlaps = Inf,
    seed = 1, max.time = 1.5
  ) +
  geom_point(data = label_quint, shape = 18, size = 3.4,
             colour = NM_PAL[["highlight"]]) +
  geom_text_repel(
    data = label_quint, aes(label = gene), size = 3.1, fontface = "bold",
    colour = "#1A1A1A", segment.size = 0.4, segment.color = "grey40",
    min.segment.length = 0, box.padding = 0.9, point.padding = 0.4,
    nudge_x = -0.06, nudge_y = 12, seed = 1
  ) +
  annotate("text", x = xrng[1] * 0.96, y = bonf_thresh, vjust = -0.6, hjust = 0,
           label = "Bonferroni P = 1.71 \u00d7 10\u207b\u2075",
           size = 2.2, colour = "grey45") +
  annotate("text", x = xrng[1] * 0.78, y = max(df$neglog10p) * 0.97,
           label = "lean-mass-harmful", size = 2.4, colour = NM_PAL[["step2"]],
           fontface = "italic", hjust = 0.5) +
  annotate("text", x = xrng[2] * 0.62, y = max(df$neglog10p) * 0.97,
           label = "lean-mass-beneficial", size = 2.4, colour = NM_PAL[["decode"]],
           fontface = "italic", hjust = 0.5) +
  scale_x_continuous(expand = expansion(mult = 0.04)) +
  scale_y_continuous(expand = expansion(mult = c(0.01, 0.06))) +
  labs(
    title = "Proteome-wide association with appendicular lean mass",
    subtitle = "2,923 Olink plasma proteins \u00b7 ALST adjusted for BMI and glycaemic status \u00b7 n \u2264 38,800",
    x = expression("PWAS effect, " * beta * " per 1-SD protein (ALST | BMI)"),
    y = expression(-log[10] * "(" * italic(P) * ")")
  ) +
  theme_nm(base_size = 8)

# ---- Quadrant panels (PWAS vs STEP) ---------------------------------------
make_quadrant <- function(step_col, step_label) {
  d <- df[!is.na(get(step_col)) & !is.na(pwas_beta)]
  d[, q := "Bonf"]
  d[is_sema == TRUE, q := "Sema"]
  d[st10_concordant | decode_concordant, q := "MR"]
  d[both_mr == TRUE, q := "Both MR"]
  d[is_quad == TRUE, q := "Quad"]
  qlev <- c("Bonf", "Sema", "MR", "Both MR", "Quad")
  d[, q := factor(q, levels = qlev)]
  qcol <- c(Bonf = NM_PAL[["grey_sig"]], Sema = NM_PAL[["sema"]],
            MR = NM_PAL[["ukbppp"]], "Both MR" = NM_PAL[["both_mr"]],
            Quad = NM_PAL[["highlight"]])
  qsh  <- c(Bonf = 16, Sema = 16, MR = 15, "Both MR" = 15, Quad = 18)
  qsz  <- c(Bonf = 0.6, Sema = 1.0, MR = 1.6, "Both MR" = 2.0, Quad = 3.0)
  d <- d[order(q)]
  yr <- range(d[[step_col]], na.rm = TRUE)
  xr <- range(d$pwas_beta, na.rm = TRUE)

  ggplot(d, aes(pwas_beta, .data[[step_col]])) +
    annotate("rect", xmin = -Inf, xmax = 0, ymin = 0, ymax = Inf,
             fill = NM_PAL[["sema"]], alpha = 0.10) +
    annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = 0,
             fill = NM_PAL[["sema"]], alpha = 0.10) +
    geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_point(aes(colour = q, shape = q, size = q), alpha = 0.75, stroke = 0) +
    scale_colour_manual(values = qcol, guide = "none") +
    scale_shape_manual(values = qsh, guide = "none") +
    scale_size_manual(values = qsz, guide = "none") +
    geom_point(data = d[is_quint == TRUE], shape = 18, size = 3.2,
               colour = NM_PAL[["highlight"]]) +
    geom_text_repel(
      data = d[is_quad == TRUE], aes(label = gene), size = 2.6, fontface = "bold",
      colour = "#1A1A1A", segment.size = 0.3, segment.color = "grey45",
      min.segment.length = 0, box.padding = 0.6, point.padding = 0.3,
      max.overlaps = Inf, seed = 7, max.time = 1.5
    ) +
    annotate("text", x = xr[1], y = yr[2], label = "semaglutide raises\nharmful protein",
             hjust = 0, vjust = 1, size = 2.1, colour = NM_PAL[["step2"]],
             fontface = "italic", lineheight = 0.9) +
    annotate("text", x = xr[2], y = yr[1], label = "semaglutide lowers\nbeneficial protein",
             hjust = 1, vjust = 0, size = 2.1, colour = NM_PAL[["step2"]],
             fontface = "italic", lineheight = 0.9) +
    scale_x_continuous(expand = expansion(mult = 0.05)) +
    scale_y_continuous(expand = expansion(mult = 0.08)) +
    labs(
      title = paste0("PWAS effect vs ", step_label, " semaglutide effect"),
      x = expression("PWAS effect, " * beta * " (ALST | BMI)"),
      y = bquote(.(step_label) ~ "treatment effect," ~ beta)
    ) +
    theme_nm(base_size = 8)
}

pB <- make_quadrant("step1_beta", "STEP 1")
pC <- make_quadrant("step2_beta", "STEP 2")

# ---- Shared legend --------------------------------------------------------
leg_lev <- c("Not significant", "Bonferroni significant",
             "UKB-PPP cis-MR concordant", "deCODE cis-MR concordant",
             "Both MR platforms concordant", "Semaglutide-aggravated",
             "Quintuple/quad-concordant")
leg_df <- data.frame(x = seq_along(leg_lev), y = 1,
                     lab = factor(leg_lev, levels = leg_lev))
leg_col <- c(NM_PAL[["grey_ns"]], NM_PAL[["grey_sig"]], NM_PAL[["ukbppp"]],
             NM_PAL[["decode"]], NM_PAL[["both_mr"]], NM_PAL[["sema"]],
             NM_PAL[["highlight"]])
leg_sh  <- c(16, 16, 15, 15, 15, 16, 18)
names(leg_col) <- leg_lev; names(leg_sh) <- leg_lev

p_leg <- ggplot(leg_df, aes(x, y, colour = lab, shape = lab)) +
  geom_point(size = 2.6) +
  scale_colour_manual(values = leg_col, name = NULL) +
  scale_shape_manual(values = leg_sh, name = NULL) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE,
                               override.aes = list(size = 2.6))) +
  theme_void(base_family = NM_FONT) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 7),
        legend.key.spacing.x = unit(0.25, "cm"))

legend_grob <- cowplot::get_legend(p_leg)

fig1 <- (pA / (pB | pC)) +
  plot_layout(heights = c(1.35, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 12))

fig1_full <- cowplot::plot_grid(fig1, legend_grob, ncol = 1,
                                rel_heights = c(1, 0.07))
save_fig(fig1_full, "Figure1_PWAS_volcano", width = 9, height = 10.5)

# ============================================================================
# FIGURE 2 — Cross-platform cis-MR concordance
# ============================================================================
cat("Figure 2: cross-platform MR concordance\n")

both <- df[!is.na(st10_beta) & !is.na(decode_beta)]
both[, cat := "Other"]
both[is_sema == TRUE, cat := "Semaglutide-aggravated"]
both[is_triple == TRUE, cat := "Triple-concordant"]
both[is_quad == TRUE, cat := "Quad-concordant"]
mlev <- c("Other", "Semaglutide-aggravated", "Triple-concordant", "Quad-concordant")
both[, cat := factor(cat, levels = mlev)]

mcol <- c(Other = NM_PAL[["grey_ns"]], "Semaglutide-aggravated" = NM_PAL[["sema"]],
          "Triple-concordant" = NM_PAL[["both_mr"]], "Quad-concordant" = NM_PAL[["highlight"]])
msh  <- c(Other = 16, "Semaglutide-aggravated" = 16, "Triple-concordant" = 15, "Quad-concordant" = 18)
msz  <- c(Other = 1.0, "Semaglutide-aggravated" = 1.6, "Triple-concordant" = 2.3, "Quad-concordant" = 3.6)

both <- both[order(cat)]
r_all    <- cor(both$st10_beta, both$decode_beta, use = "complete.obs")
r_triple <- cor(both[is_triple == TRUE]$st10_beta, both[is_triple == TRUE]$decode_beta,
                use = "complete.obs")

# Labels: quad bold; a limited set of triple labels chosen to spread out.
lab_quad   <- both[is_quad == TRUE]
lab_triple <- both[is_triple == TRUE & is_quad == FALSE][order(st10_beta)][
  seq(1, .N, length.out = min(8, .N)) |> round() |> unique()]

fig2 <- ggplot(both, aes(st10_beta, decode_beta)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = "grey60", linewidth = 0.35) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_smooth(method = "lm", se = TRUE, colour = NM_PAL[["ukbppp"]],
              fill = NM_PAL[["ukbppp"]], linewidth = 0.5, alpha = 0.12) +
  geom_point(aes(colour = cat, shape = cat, size = cat), alpha = 0.8, stroke = 0) +
  scale_colour_manual(values = mcol, name = NULL) +
  scale_shape_manual(values = msh, name = NULL) +
  scale_size_manual(values = msz, guide = "none") +
  geom_point(data = both[is_quint == TRUE], shape = 18, size = 3.8,
             colour = NM_PAL[["highlight"]]) +
  geom_text_repel(
    data = lab_triple, aes(label = gene), size = 2.3, colour = "grey25",
    segment.size = 0.22, segment.color = "grey65", min.segment.length = 0,
    box.padding = 0.55, point.padding = 0.3, max.overlaps = Inf,
    seed = 3, max.time = 2
  ) +
  geom_text_repel(
    data = lab_quad, aes(label = gene), size = 2.9, fontface = "bold",
    colour = "#1A1A1A", segment.size = 0.35, segment.color = "grey40",
    min.segment.length = 0, box.padding = 0.8, point.padding = 0.4,
    max.overlaps = Inf, seed = 3, max.time = 2
  ) +
  annotate("text", x = max(both$st10_beta, na.rm = TRUE),
           y = min(both$decode_beta, na.rm = TRUE),
           label = sprintf("italic(r) == %.2f ~ '(all)'", r_all),
           parse = TRUE, hjust = 1, vjust = -1.4, size = 2.6, colour = "grey35") +
  annotate("text", x = max(both$st10_beta, na.rm = TRUE),
           y = min(both$decode_beta, na.rm = TRUE),
           label = sprintf("italic(r) == %.2f ~ '(triple-concordant)'", r_triple),
           parse = TRUE, hjust = 1, vjust = -0.1, size = 2.6, colour = "grey35") +
  scale_x_continuous(expand = expansion(mult = 0.05)) +
  scale_y_continuous(expand = expansion(mult = 0.05)) +
  labs(
    title = "Cross-platform cis-MR concordance",
    subtitle = "Independent instruments, zero sample overlap, orthogonal proteomic platforms",
    x = expression("UKB-PPP cis-MR effect, " * beta * " (ALST | BMI)"),
    y = expression("deCODE cis-MR effect, " * beta * " (ALST | BMI)")
  ) +
  theme_nm(base_size = 8) +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2.6)),
         shape = guide_legend(nrow = 1))

save_fig(fig2, "Figure2_MR_concordance", width = 7.2, height = 7.4)

# ============================================================================
# FIGURE 3 — Convergent-evidence forest (quad/quintuple-concordant)
# ============================================================================
cat("Figure 3: convergent-evidence forest\n")

qd <- df[gene %in% quad_genes]
build_row <- function(g, mod, b, s, p) data.table(gene = g, modality = mod,
                                                   beta = b, se = s, pval = p)
rows <- list()
for (i in seq_len(nrow(qd))) {
  g <- qd$gene[i]
  rows <- c(rows, list(
    build_row(g, "PWAS",       qd$pwas_beta[i],  qd$pwas_se[i],  qd$pwas_pval[i]),
    build_row(g, "UKB-PPP MR", qd$st10_beta[i],  qd$st10_se[i],  qd$st10_pval[i]),
    build_row(g, "deCODE MR",  qd$decode_beta[i],qd$decode_se[i],qd$decode_pval[i]),
    build_row(g, "STEP 1",     qd$step1_beta[i], qd$step1_se[i], qd$step1_pval[i]),
    build_row(g, "STEP 2",     qd$step2_beta[i], qd$step2_se[i], qd$step2_pval[i])
  ))
}
fd <- rbindlist(rows)[!is.na(beta)]
fd[, `:=`(ci_lo = beta - 1.96 * se, ci_hi = beta + 1.96 * se)]

mod_lev <- c("PWAS", "UKB-PPP MR", "deCODE MR", "STEP 1", "STEP 2")
fd[, modality := factor(modality, levels = rev(mod_lev))]

# Order genes by PWAS effect; bold gene strip labels, quintuple emphasised.
gene_order <- qd[order(pwas_beta)]$gene
fd[, gene := factor(gene, levels = gene_order)]

# Annotate each row with BOTH the effect estimate and the exact two-sided P,
# as a parseable plotmath expression: "beta == -0.26 ~ '(P=' ... ')'".
# P is rendered in scientific form with a proper x10^n superscript when small,
# otherwise as a 3-dp decimal. This removes the ambiguity of a bare P value.
make_bp_label <- function(beta, pval) {
  b_txt <- formatC(beta, format = "f", digits = 2)
  out <- character(length(pval))
  for (i in seq_along(pval)) {
    p <- pval[i]
    if (is.na(p)) { out[i] <- sprintf("beta == %s", b_txt[i]); next }
    if (p < 1e-3) {
      e <- formatC(p, format = "e", digits = 1)        # e.g. "1.5e-85"
      mant <- sub("e.*$", "", e)
      expo <- as.integer(sub("^.*e", "", e))
      out[i] <- sprintf("beta == %s ~ '('*italic(P)*' = '*%s%%*%%10^%d*')'",
                        b_txt[i], mant, expo)
    } else {
      out[i] <- sprintf("beta == %s ~ '('*italic(P)*' = '*%s*')'",
                        b_txt[i], formatC(p, format = "f", digits = 3))
    }
  }
  out
}
fd[, bp_label := make_bp_label(beta, pval)]

mod_col <- c(PWAS = NM_PAL[["pwas"]], "UKB-PPP MR" = NM_PAL[["ukbppp"]],
             "deCODE MR" = NM_PAL[["decode"]], "STEP 1" = NM_PAL[["step1"]],
             "STEP 2" = NM_PAL[["step2"]])
mod_sh  <- c(PWAS = 16, "UKB-PPP MR" = 15, "deCODE MR" = 15, "STEP 1" = 17, "STEP 2" = 17)

xpad <- (max(fd$ci_hi) - min(fd$ci_lo)) * 0.03

fig3 <- ggplot(fd, aes(beta, modality, colour = modality, shape = modality)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey65", linewidth = 0.35) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.28, linewidth = 0.5) +
  geom_point(size = 2.3) +
  # Both effect estimate and exact two-sided P, placed past the CI end so they
  # never overlap the point/bar; left-justified, parsed plotmath.
  geom_text(aes(x = ci_hi + xpad, label = bp_label), parse = TRUE, hjust = 0,
            size = 1.9, colour = "grey25", show.legend = FALSE) +
  facet_grid(gene ~ ., switch = "y") +
  scale_colour_manual(values = mod_col, name = "Evidence stream",
                      breaks = mod_lev) +
  scale_shape_manual(values = mod_sh, name = "Evidence stream",
                     breaks = mod_lev) +
  scale_x_continuous(expand = expansion(mult = c(0.04, 0.42))) +
  labs(
    title = "Convergent evidence across five streams for quad-concordant targets",
    subtitle = "Points and bars are \u03b2 \u00b1 95% CI; each row annotated with \u03b2 and exact two-sided P; PROC and ITIH3 are quintuple-concordant",
    x = expression("Effect estimate, " * beta),
    y = NULL
  ) +
  theme_nm(base_size = 8) +
  theme(
    strip.placement = "outside",
    strip.text.y.left = element_text(face = "bold", angle = 0, hjust = 1, size = 8.5),
    panel.spacing = unit(0.5, "lines"),
    panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
    legend.position = "bottom",
    axis.text.y = element_text(size = 7)
  ) +
  guides(colour = guide_legend(nrow = 1), shape = guide_legend(nrow = 1))

save_fig(fig3, "Figure3_sema_aggravated_landscape", width = 9.2, height = 9.2)

# ============================================================================
# FIGURE 4 — PROC: bariatric surgery vs semaglutide
#   Values hard-coded from source (Causalome Int J Obes 2025; STEP 1/2).
# ============================================================================
cat("Figure 4: PROC bariatric vs semaglutide\n")

bari <- data.table(
  tp     = factor(c("1 mo", "3 mo", "6 mo", "12 mo", "24 mo"),
                  levels = c("1 mo", "3 mo", "6 mo", "12 mo", "24 mo")),
  log2fc = c(-0.222091642, -0.230890313, -0.2400025, -0.209160625, -0.260499444),
  se     = c(0.05229719614115792, 0.052911251693388, 0.05297136515001731,
             0.052528451985546204, 0.0493192954799295),
  pval   = c(4.4728e-05, 2.8413e-05, 1.4667e-05, 1.2131e-04, 6.2759e-07)
)
bari[, `:=`(lo = log2fc - 1.96 * se, hi = log2fc + 1.96 * se, star = nm_stars(pval))]

sema <- data.table(
  trial = factor(c("STEP 1\n(68 wk)", "STEP 2\n(68 wk)"),
                 levels = c("STEP 1\n(68 wk)", "STEP 2\n(68 wk)")),
  beta  = c(0.229, 0.247),
  se    = c(0.059, 0.0898),
  pval  = c(1.09e-04, 6.18e-03)
)
sema[, `:=`(lo = beta - 1.96 * se, hi = beta + 1.96 * se, star = nm_stars(pval))]

p4a <- ggplot(bari, aes(tp, log2fc, group = 1)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0,
           fill = NM_PAL[["ukbppp"]], alpha = 0.05) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.4) +
  geom_line(colour = NM_PAL[["ukbppp"]], linewidth = 0.7) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.12,
                colour = NM_PAL[["ukbppp"]], linewidth = 0.6) +
  geom_point(colour = NM_PAL[["ukbppp"]], fill = "white", shape = 21,
             size = 2.6, stroke = 1) +
  geom_text(aes(y = lo - 0.018, label = star), colour = NM_PAL[["ukbppp"]],
            fontface = "bold", size = 3) +
  annotate("text", x = 4.6, y = 0.06,
           label = "PROC \u2193\n(lean-mass\nprotective)", hjust = 0.5,
           size = 2.4, fontface = "italic", colour = NM_PAL[["ukbppp"]],
           lineheight = 0.9) +
  scale_y_continuous(limits = c(-0.42, 0.12), breaks = seq(-0.4, 0.1, 0.1)) +
  labs(
    title = "Bariatric surgery (RYGB + VSG)",
    subtitle = "n = 114, within-subject \u00b7 Olink Explore HT",
    x = "Time after surgery",
    y = expression("PROC " * log[2] * " fold-change (post vs pre)")
  ) +
  theme_nm(base_size = 8)

p4b <- ggplot(sema, aes(trial, beta, fill = trial)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0, ymax = Inf,
           fill = NM_PAL[["step2"]], alpha = 0.05) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.4) +
  geom_col(width = 0.6, colour = "white") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.12,
                colour = "grey25", linewidth = 0.6) +
  geom_text(aes(y = hi + 0.02, label = star), colour = NM_PAL[["step2"]],
            fontface = "bold", size = 3) +
  annotate("text", x = 2, y = -0.06,
           label = "PROC \u2191\n(lean-mass\nharmful)", hjust = 0.5,
           size = 2.4, fontface = "italic", colour = NM_PAL[["step2"]],
           lineheight = 0.9) +
  scale_fill_manual(values = c(NM_PAL[["step2"]], NM_PAL[["step1"]]), guide = "none") +
  scale_y_continuous(limits = c(-0.1, 0.5), breaks = seq(0, 0.5, 0.1)) +
  labs(
    title = "Semaglutide 2.4 mg",
    subtitle = "STEP 1/2 randomised trials",
    x = NULL,
    y = expression("PROC treatment effect, " * beta)
  ) +
  theme_nm(base_size = 8)

fig4 <- (p4a | p4b) +
  plot_layout(widths = c(2.3, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 12))

save_fig(fig4, "Figure4_PROC_bariatric_vs_sema", width = 9, height = 4.6)

# ============================================================================
# FIGURE 5 — MoTrPAC rat endurance-training heatmap (ITIH3, PROC)
#   logFC + P values hard-coded from pass1b-06 timewise DEA (verified accessions)
# ============================================================================
cat("Figure 5: MoTrPAC rat heatmap\n")

tissues <- c("Gastrocnemius", "Heart", "Kidney", "Lung", "Liver", "White adipose")
tps     <- c("1w", "2w", "4w", "8w")

mk <- function(v) matrix(v, nrow = 6, ncol = 4, byrow = TRUE)

itih3_m_fc <- mk(c( 0.3323, 0.1837, 0.2326, 0.1005,
                   -0.1829,-0.1750,-0.3142,-0.3763,
                   -0.0050, 0.0158,-0.0830,-0.0849,
                    0.0976, 0.0221, 0.0243,-0.0229,
                    0.0687, 0.0512, 0.0342,-0.0618,
                    0.0466, 0.0504,-0.0146,-0.3474))
itih3_m_pv <- mk(c(0.1476,0.4171,0.3059,0.6707, 0.0078,0.0105,3.54e-05,2.58e-06,
                   0.9208,0.7539,0.1081,0.1007, 0.1325,0.7277,0.7030,0.7185,
                   0.4052,0.5338,0.6770,0.4538, 0.7399,0.7196,0.9169,0.0185))
itih3_f_fc <- mk(c(-0.3405,-0.4679,-0.3580,-0.4221, 0.0072,-0.0471,-0.1887,-0.1229,
                   -0.0942,-0.0782,-0.1485,-0.0565, -0.0877,-0.0666,-0.0851,-0.1587,
                   -0.1032,-0.0268,-0.1481, 0.0574, -0.0111, 0.1756, 0.0632,-0.0245))
itih3_f_pv <- mk(c(0.0660,0.0139,0.0541,0.0250, 0.9254,0.5438,0.0203,0.1200,
                   0.0387,0.0821,0.0019,0.2031, 0.1636,0.2868,0.1762,0.0152,
                   0.1925,0.7183,0.0545,0.4424, 0.8961,0.0468,0.4599,0.7741))
proc_m_fc <- mk(c(-0.1594, 0.0791, 0.0362, 0.2053, -0.1293,-0.1599,-0.0928,-0.0767,
                  -0.0019,-0.0198,-0.0068, 0.0417, -0.0362,-0.0726, 0.0456, 0.1029,
                   0.0461, 0.0950,-0.0360,-0.1881, NA,NA,NA,NA))
proc_m_pv <- mk(c(0.6538,0.8235,0.9186,0.5646, 0.0192,0.0047,0.0852,0.1512,
                  0.9745,0.7396,0.9093,0.4861, 0.4874,0.1684,0.3820,0.0551,
                  0.5682,0.2440,0.6552,0.0258, NA,NA,NA,NA))
proc_f_fc <- mk(c( 0.3044,-0.2220, 0.0794,-0.0441, 0.0290,-0.0810, 0.0045,-0.0023,
                  -0.0617, 0.1416, 0.0660, 0.1558, 0.0486,-0.0168, 0.1121, 0.1353,
                   0.0005, 0.0257, 0.0612, 0.0508, NA,NA,NA,NA))
proc_f_pv <- mk(c(0.2651,0.4104,0.7655,0.8683, 0.5250,0.0831,0.9216,0.9589,
                  0.6084,0.2443,0.5835,0.2013, 0.3669,0.7534,0.0433,0.0164,
                  0.9926,0.6236,0.2473,0.3350, NA,NA,NA,NA))

to_long <- function(fc, pv, protein, sex) {
  dt <- data.table(
    tissue = rep(tissues, times = 4),
    tp     = rep(tps, each = 6),
    logfc  = as.vector(fc),
    pval   = as.vector(pv)
  )
  dt[, `:=`(protein = protein, sex = sex)]
  dt
}
hm <- rbindlist(list(
  to_long(itih3_m_fc, itih3_m_pv, "ITIH3", "Male"),
  to_long(itih3_f_fc, itih3_f_pv, "ITIH3", "Female"),
  to_long(proc_m_fc,  proc_m_pv,  "PROC",  "Male"),
  to_long(proc_f_fc,  proc_f_pv,  "PROC",  "Female")
))
hm[, tissue := factor(tissue, levels = rev(tissues))]
hm[, tp     := factor(tp, levels = tps)]
hm[, protein := factor(protein, levels = c("ITIH3", "PROC"))]
hm[, sex     := factor(sex, levels = c("Male", "Female"))]
hm[, star    := nm_stars(pval)]
hm[, lab     := ifelse(is.na(logfc), "n.d.",
                       paste0(formatC(logfc, format = "f", digits = 2), star))]
hm[, txt_col := ifelse(is.na(logfc), "grey55",
                       ifelse(abs(logfc) > 0.30, "white", "grey15"))]
hm[, txt_face := ifelse(!is.na(pval) & pval < 0.05, "bold", "plain")]

fig5 <- ggplot(hm, aes(tp, tissue, fill = logfc)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_tile(data = hm[is.na(logfc)], fill = "grey90", colour = "white", linewidth = 1) +
  geom_text(aes(label = lab, colour = txt_col, fontface = txt_face), size = 2.1) +
  facet_grid(protein ~ sex, switch = "y") +
  scale_fill_gradientn(colours = nm_diverging(256), limits = c(-0.5, 0.5),
                       oob = scales::squish, na.value = "grey90",
                       breaks = seq(-0.5, 0.5, 0.25),
                       name = "logFC\n(trained vs\nsedentary)") +
  scale_colour_identity() +
  coord_equal() +
  labs(
    title = "Endurance-training regulation of ITIH3 and PROC across rat tissues",
    subtitle = "MoTrPAC pass1b-06 \u00b7 timewise logFC \u00b7 *P<0.05, **P<0.01, ***P<0.001 \u00b7 n.d., not detected",
    x = "Training duration", y = NULL
  ) +
  theme_nm(base_size = 8) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    panel.spacing = unit(0.8, "lines"),
    strip.placement = "outside",
    strip.text.y.left = element_text(face = "bold.italic", angle = 0, size = 10),
    strip.text.x = element_text(face = "bold", size = 9),
    legend.title = element_text(size = 7),
    legend.key.height = unit(0.9, "cm")
  )

save_fig(fig5, "Figure5_MoTrPAC_rat_heatmap", width = 9, height = 7)

# ============================================================================
# SUPPLEMENTARY FIGURE 1 — protein correlation heatmap
# ============================================================================
cat("Supp Fig 1: protein correlation heatmap\n")

corr_path <- file.path(OUT, "protein_correlation_matrix_quad7.csv")
if (file.exists(corr_path)) {
  cm <- as.matrix(fread(corr_path), rownames = 1)
  cl <- data.table(
    g1 = rep(rownames(cm), times = ncol(cm)),
    g2 = rep(colnames(cm), each = nrow(cm)),
    r  = as.vector(cm)
  )
  ord <- rownames(cm)
  cl[, g1 := factor(g1, levels = ord)]
  cl[, g2 := factor(g2, levels = rev(ord))]
  figs1 <- ggplot(cl, aes(g1, g2, fill = r)) +
    geom_tile(colour = "white", linewidth = 1) +
    geom_text(aes(label = formatC(r, format = "f", digits = 2),
                  colour = ifelse(abs(r) > 0.6, "white", "grey15")),
              size = 2.4) +
    scale_fill_gradientn(colours = nm_diverging(256), limits = c(-1, 1),
                         breaks = seq(-1, 1, 0.5), name = "Pearson r") +
    scale_colour_identity() +
    coord_equal() +
    labs(title = "Correlation structure of quintuple/quad-concordant proteins",
         x = NULL, y = NULL) +
    theme_nm(base_size = 8) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1),
          legend.key.height = unit(0.9, "cm"))
  save_fig(figs1, "FigS_protein_correlation_heatmap", width = 6.5, height = 6)
} else {
  cat("  (correlation matrix not found, skipping)\n")
}

cat("\nAll figures regenerated in", OUT, "\n")
