#!/usr/bin/env Rscript
# ============================================================================
# Shared Nature Medicine-style theme + palette for the ALST manuscript figures
# ----------------------------------------------------------------------------
# Design choices follow Nature Medicine figure guidelines:
#   - Sans-serif (Helvetica/Arial-equivalent) throughout
#   - Minimum effective font ~7 pt at final print size
#   - Thin (0.3 pt) axis lines, no chartjunk, no heavy gridlines
#   - Colour-blind-safe categorical palette (Okabe-Ito derived)
#   - Two-sided exact P values; error bars defined in captions
# This file only defines helpers; it draws nothing.
# ============================================================================



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(ggplot2)
})

# Base font family: device "sans" maps to Helvetica/Arial-equivalent.
NM_FONT <- "sans"

# ---- Colour-blind-safe categorical palette (Okabe-Ito derived) -------------
# Used consistently for evidence streams across all figures.
NM_PAL <- c(
  grey_ns    = "#C9CCD1",  # not significant / background
  grey_sig   = "#8A9099",  # Bonferroni-significant, no MR
  pwas       = "#2D3A4A",  # PWAS (dark slate)
  ukbppp     = "#0072B2",  # UKB-PPP MR (blue)
  decode     = "#009E73",  # deCODE MR (bluish green)
  both_mr    = "#D55E00",  # both MR platforms (vermillion)
  step1      = "#E69F00",  # STEP 1 (orange)
  step2      = "#CC3311",  # STEP 2 (red)
  sema       = "#F0A3A3",  # semaglutide-aggravated
  highlight  = "#CC79A7"   # quintuple/quad-concordant key targets (magenta)
)

# Diverging palette for heatmaps (blue-white-red, colour-blind tolerable)
nm_diverging <- function(n = 256) {
  grDevices::colorRampPalette(
    c("#2166AC", "#4393C3", "#92C5DE", "#D1E5F0",
      "#F7F7F7",
      "#FDDBC7", "#F4A582", "#D6604D", "#B2182B")
  )(n)
}

# ---- The shared theme ------------------------------------------------------
theme_nm <- function(base_size = 8, base_family = NM_FONT) {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      text             = element_text(colour = "#1A1A1A"),
      plot.title       = element_text(face = "bold", size = base_size + 2,
                                      hjust = 0, margin = margin(b = 4)),
      plot.subtitle    = element_text(size = base_size, colour = "#4D4D4D",
                                      margin = margin(b = 6)),
      plot.tag         = element_text(face = "bold", size = base_size + 4),
      axis.line        = element_line(linewidth = 0.3, colour = "#1A1A1A"),
      axis.ticks       = element_line(linewidth = 0.3, colour = "#1A1A1A"),
      axis.ticks.length = unit(2, "pt"),
      axis.title       = element_text(size = base_size + 1),
      axis.text        = element_text(size = base_size, colour = "#1A1A1A"),
      legend.title     = element_text(size = base_size, face = "bold"),
      legend.text      = element_text(size = base_size - 0.5),
      legend.key.size  = unit(0.32, "cm"),
      legend.background = element_blank(),
      legend.margin    = margin(2, 2, 2, 2),
      plot.margin      = margin(8, 12, 8, 8),
      strip.background = element_blank(),
      strip.text       = element_text(size = base_size, face = "bold")
    )
}

# Significance star helper (two-sided)
nm_stars <- function(p) {
  ifelse(is.na(p), "",
  ifelse(p < 1e-3, "***",
  ifelse(p < 1e-2, "**",
  ifelse(p < 5e-2, "*", ""))))
}

# Compact exact P-value formatter for in-panel annotation
nm_pfmt <- function(p) {
  ifelse(is.na(p), NA_character_,
  ifelse(p < 1e-3,
         formatC(p, format = "e", digits = 1),
         formatC(p, format = "f", digits = 3)))
}

cat("nm_theme.R loaded\n")
