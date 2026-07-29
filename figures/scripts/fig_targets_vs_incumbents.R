#!/usr/bin/env Rscript
# Compare ITIH3 / HYAL1 (candidate targets) vs the incumbent muscle-pharma axis
# (MSTN/GDF8, INHBB/activin B) using cross-platform cis-MR on lean mass (ALST),
# plus downstream grip-strength cis-MR for the two candidate targets.
# All estimates are pre-computed; this script only assembles the forest plots.



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

OUT_DIR <- FIGURES_DIR
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- Panel A: cis-MR effect on lean mass (ALST), UKB-PPP vs deCODE ----
alst <- data.table(
  protein  = c("ITIH3","ITIH3", "HYAL1","HYAL1", "INHBB","INHBB", "MSTN"),
  class    = c("Candidate target","Candidate target","Candidate target","Candidate target",
               "Incumbent (activin/ActRII)","Incumbent (activin/ActRII)","Incumbent (myostatin)"),
  platform = c("UKB-PPP (Olink)","deCODE (SomaScan)","UKB-PPP (Olink)","deCODE (SomaScan)",
               "UKB-PPP (Olink)","deCODE (SomaScan)","UKB-PPP (Olink)"),
  b  = c(-0.0818, -0.0338, -0.1002, -0.2504, -0.0842, -0.0790,  0.3467),
  se = c( 0.0217,  0.0109,  0.0234,  0.0487,  0.0179,  0.0334,  0.1043)
)
# MSTN deCODE = no significant cis instrument (cannot be tested externally)
alst_note <- data.table(protein = "MSTN", platform = "deCODE (SomaScan)",
                        label = "no cis instrument", b = 0)

alst[, `:=`(lo = b - 1.96 * se, hi = b + 1.96 * se)]
alst[, ylab := c("ITIH3"="ITIH3 (candidate)", "HYAL1"="HYAL1 (candidate)",
                 "INHBB"="INHBB / activin B (proxy)", "MSTN"="MSTN / GDF8 (incumbent)")[as.character(protein)]]
alst[, ylab := factor(ylab, levels = c("MSTN / GDF8 (incumbent)","INHBB / activin B (proxy)",
                                       "HYAL1 (candidate)","ITIH3 (candidate)"))]
alst[, platform := factor(platform, levels = c("UKB-PPP (Olink)","deCODE (SomaScan)"))]

pA <- ggplot(alst, aes(x = b, y = ylab, colour = platform)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = lo, xmax = hi),
                 height = 0.18, position = position_dodge(width = 0.55), linewidth = 0.7) +
  geom_point(aes(shape = platform), size = 3.2,
             position = position_dodge(width = 0.55)) +
  annotate("text", x = 0.05, y = 1.28, label = "MSTN: no deCODE cis instrument",
           hjust = 0, size = 3, fontface = "italic", colour = "grey35") +
  scale_colour_manual(values = c("UKB-PPP (Olink)" = "#1b6ca8",
                                 "deCODE (SomaScan)" = "#c8452a")) +
  scale_shape_manual(values = c("UKB-PPP (Olink)" = 16, "deCODE (SomaScan)" = 17)) +
  labs(title = "A. Causal effect on lean mass (ALST), cis-MR",
       subtitle = "beta = change in ALST (kg) per SD higher protein  |  negative = inhibition builds muscle",
       x = expression("cis-MR "*beta*" (kg per SD, 95% CI)"), y = NULL,
       colour = "Instrument source", shape = "Instrument source") +
  theme_bw(base_size = 12) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"))

# ---- Panel B: downstream grip strength (deCODE cis-MR) ----
# Candidate targets benchmarked against the activin/TGF-beta axis on the SAME
# deCODE (Iceland) -> UKB grip design (right = ukb-b-10215, left = ukb-a-374).
# Candidate values: results/mr_decode_grip_strength/mr_decode_grip_primary.csv
# Incumbent/proxy values: results/mr_decode_grip_activin/mr_decode_grip_activin_primary.csv
# MSTN/GDF8, GDF11, FST, TGFB1, ACVR2A/B: no significant deCODE cis instrument (untestable).
grip <- data.table(
  gene  = c("ITIH3","ITIH3", "HYAL1","HYAL1",
            "INHBB","INHBB", "INHBA","INHBA", "INHBC","INHBC",
            "WFIKKN1","WFIKKN1", "WFIKKN2","WFIKKN2"),
  hand  = rep(c("Grip (right)","Grip (left)"), times = 7),
  class = c(rep("Candidate target", 4),
            rep("Incumbent activin proxy", 6),
            rep("Antagonist / modulator", 4)),
  b  = c(-0.00577, -0.01163,  -0.02417, -0.03029,
         -0.00690, -0.01317,  -0.00953,  0.02031,   0.00241, -0.00348,
          0.00991, -0.00539,  -0.00767, -0.01042),
  se = c( 0.00257,  0.00303,   0.00931,  0.01101,
          0.00430,  0.00502,   0.01647,  0.01938,   0.00198,  0.00233,
          0.00962,  0.01131,   0.00400,  0.00472)
)
grip[, `:=`(lo = b - 1.96*se, hi = b + 1.96*se)]
grip[, ylab := c("ITIH3"="ITIH3 (candidate)", "HYAL1"="HYAL1 (candidate)",
                 "INHBB"="INHBB / activin B (proxy)", "INHBA"="INHBA / activin A (proxy)",
                 "INHBC"="INHBC (proxy)", "WFIKKN1"="WFIKKN1 (antagonist)",
                 "WFIKKN2"="WFIKKN2 (antagonist)")[as.character(gene)]]
grip[, ylab := factor(ylab, levels = rev(c(
  "ITIH3 (candidate)","HYAL1 (candidate)",
  "INHBB / activin B (proxy)","INHBA / activin A (proxy)","INHBC (proxy)",
  "WFIKKN1 (antagonist)","WFIKKN2 (antagonist)")))]
grip[, class := factor(class, levels = c("Candidate target","Incumbent activin proxy",
                                         "Antagonist / modulator"))]
grip[, hand := factor(hand, levels = c("Grip (right)","Grip (left)"))]

grip_cols <- c("Candidate target" = "#2a7f4f",
               "Incumbent activin proxy" = "#e08a1e",
               "Antagonist / modulator" = "#1b6ca8")

pB <- ggplot(grip, aes(x = b, y = ylab, colour = class)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = lo, xmax = hi, group = hand),
                 height = 0.18, position = position_dodge(width = 0.6), linewidth = 0.7) +
  geom_point(aes(shape = hand), size = 3, position = position_dodge(width = 0.6)) +
  annotate("text", x = -Inf, y = 0.6,
           label = "  MSTN/GDF8, GDF11, FST, ACVR2A/B: no deCODE cis instrument (untestable)",
           hjust = 0, vjust = 0, size = 2.7, fontface = "italic", colour = "grey35") +
  scale_colour_manual(values = grip_cols) +
  scale_shape_manual(values = c("Grip (right)" = 16, "Grip (left)" = 17)) +
  labs(title = "B. Downstream function: hand grip strength (deCODE cis-MR)",
       subtitle = expression("candidates benchmarked vs activin axis  |  negative "*beta*" = inhibition improves grip"),
       x = expression("cis-MR "*beta*" (SD grip per SD protein, 95% CI)"), y = NULL,
       colour = "Class", shape = "Hand") +
  theme_bw(base_size = 12) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"))

# ---- Panel C: full on-panel activin/TGF-beta pathway context (PWAS) ----
# Observational PWAS (BMI+Glyc-adjusted) is the only layer complete across the
# whole axis (most modulators have no cis instrument for MR).
ctx <- data.table(
  gene  = c("ITIH3","HYAL1", "MSTN", "INHBB","INHBC", "FST","FSTL3","WFIKKN1","WFIKKN2","TGFB1"),
  group = c("Candidate target","Candidate target",
            "Incumbent ligand (on-panel)",
            "Activin B / ActRII proxy","Activin B / ActRII proxy",
            "Antagonist / modulator","Antagonist / modulator","Antagonist / modulator",
            "Antagonist / modulator","Related TGF-beta"),
  b  = c(-0.2211, -0.1723,  0.2245, -0.1065, -0.1986, -0.1435, -0.0650,  0.1188, -0.1890, -0.0630),
  se = c( 0.0141,  0.0135,  0.0147,  0.0160,  0.0147,  0.0135,  0.0157,  0.0142,  0.0141,  0.0136)
)
ctx[, `:=`(lo = b - 1.96*se, hi = b + 1.96*se)]
ctx[, gene := factor(gene, levels = ctx[order(b)]$gene)]
ctx[, group := factor(group, levels = c("Candidate target","Incumbent ligand (on-panel)",
                                        "Activin B / ActRII proxy","Antagonist / modulator","Related TGF-beta"))]

grp_cols <- c("Candidate target"="#2a7f4f","Incumbent ligand (on-panel)"="#c8452a",
              "Activin B / ActRII proxy"="#e08a1e","Antagonist / modulator"="#1b6ca8",
              "Related TGF-beta"="grey50")

pC <- ggplot(ctx, aes(x = b, y = gene, colour = group)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2, linewidth = 0.7) +
  geom_point(size = 3) +
  scale_colour_manual(values = grp_cols) +
  labs(title = "C. Wider activin / TGF-beta axis: observational PWAS (on-panel members)",
       subtitle = "NOT on Olink panel (untestable): Activin A (INHBA), ActRIIA/B (ACVR2A/B), GDF11",
       x = expression("PWAS "*beta*" on ALST (kg per SD, 95% CI)"), y = NULL, colour = NULL) +
  theme_bw(base_size = 12) +
  theme(legend.position = "right", panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(face = "italic", colour = "grey30"))

fig <- pA / pB / pC + plot_layout(heights = c(0.95, 1.25, 1.2))

ggsave(file.path(OUT_DIR, "Fig_targets_vs_incumbents_MR.pdf"), fig, width = 11, height = 14.5)
ggsave(file.path(OUT_DIR, "Fig_targets_vs_incumbents_MR.png"), fig, width = 11, height = 14.5, dpi = 300)
cat("Wrote Fig_targets_vs_incumbents_MR.pdf/.png to", OUT_DIR, "\n")
