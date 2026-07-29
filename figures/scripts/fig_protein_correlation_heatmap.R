#!/usr/bin/env Rscript
# Lower-triangle Pearson correlation heatmap among the 7 quad-concordant
# ALST-associated proteins, using UKB Olink source data.



# Resolve all input/output paths through the repository configuration.
source(file.path(Sys.getenv("ALST_REPO", "."), "config/config.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(reshape2)
  library(RColorBrewer)
})


MAIN_RDS      <- PEWAS_DATA_RDS
PROT_EIDS_RDS <- OLINK_EIDS_RDS
QUAD_FILE     <- file.path(RESULTS_DIR, "ALST_master_evidence_table_quad_concordant.csv")

OUT_DIR <- FIGURES_DIR
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# --- 1. Identify proteins and column names ---
quad <- fread(QUAD_FILE)
cat("Quad-concordant proteins:", paste(quad$gene, collapse = ", "), "\n")

protein_map <- data.table(
  gene     = quad$gene,
  olink_id = quad$olink_idx,
  col_name = paste0("protein_x.", quad$olink_idx)
)
print(protein_map)

# --- 2. Load UKB data (only needed columns) ---
cat("\nLoading main dataframe...\n")
main_df <- readRDS(MAIN_RDS)
setDT(main_df)

load(PROT_EIDS_RDS)
if (exists("olink_eids_for_proteins_gwas")) {
  olink_eids <- olink_eids_for_proteins_gwas
} else {
  eid_var <- grep("eid|EID|olink", ls(), ignore.case = TRUE, value = TRUE)
  olink_eids <- get(eid_var[1])
}

df <- main_df[eid %in% olink_eids]
cat("Olink subsample:", format(nrow(df), big.mark = ","), "rows\n")
rm(main_df); invisible(gc())

keep_cols <- intersect(protein_map$col_name, names(df))
missing   <- setdiff(protein_map$col_name, names(df))
if (length(missing) > 0) cat("WARNING — missing columns:", paste(missing, collapse = ", "), "\n")
cat("Protein columns present:", length(keep_cols), "of", nrow(protein_map), "\n")

prot_df <- df[, ..keep_cols]
rm(df); invisible(gc())

gene_labels <- protein_map$gene[match(keep_cols, protein_map$col_name)]
setnames(prot_df, keep_cols, gene_labels)

# --- 3. Pearson correlation ---
cor_mat <- cor(prot_df, use = "pairwise.complete.obs", method = "pearson")
cat("\nCorrelation matrix:\n")
print(round(cor_mat, 3))

n_mat <- crossprod(!is.na(as.matrix(prot_df)))
cat("\nPairwise N (min:", min(n_mat), " max:", max(n_mat), ")\n")

# --- 4. Lower-triangle heatmap (Nature Medicine style) ---
# Mask upper triangle
cor_lower <- cor_mat
cor_lower[upper.tri(cor_lower)] <- NA
diag(cor_lower) <- NA

melted <- melt(cor_lower, na.rm = TRUE)
names(melted) <- c("Var1", "Var2", "r")

gene_order <- protein_map$gene[protein_map$col_name %in% keep_cols]
melted$Var1 <- factor(melted$Var1, levels = gene_order)
melted$Var2 <- factor(melted$Var2, levels = gene_order)

p <- ggplot(melted, aes(x = Var2, y = Var1, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = ifelse(abs(r) < 0.005, "0.00", sprintf("%.2f", r))),
            size = 3.8, colour = "black", fontface = "plain") +
  scale_fill_gradient2(
    low  = "#2166AC",  mid = "white", high = "#B2182B",
    midpoint = 0, limits = c(-1, 1),
    name = expression(italic(r)),
    breaks = seq(-1, 1, 0.5)
  ) +
  scale_x_discrete(position = "bottom") +
  scale_y_discrete(limits = rev(levels(melted$Var1))) +
  coord_fixed() +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 13) +
  theme(
    text             = element_text(family = "sans"),
    axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1,
                                     face = "italic", size = 12, colour = "black"),
    axis.text.y      = element_text(face = "italic", size = 12, colour = "black"),
    panel.grid       = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA),
    legend.position  = "right",
    legend.title     = element_text(size = 12),
    legend.text      = element_text(size = 10),
    legend.key.height = unit(1.5, "cm"),
    legend.key.width  = unit(0.4, "cm"),
    plot.margin      = margin(10, 10, 10, 10)
  )

out_pdf <- file.path(OUT_DIR, "FigS_protein_correlation_heatmap.pdf")
out_png <- file.path(OUT_DIR, "FigS_protein_correlation_heatmap.png")

ggsave(out_pdf, p, width = 6, height = 5, device = cairo_pdf)
ggsave(out_png, p, width = 6, height = 5, dpi = 300)

cat("\nSaved:", out_pdf, "\n")
cat("Saved:", out_png, "\n")

# Also save the correlation matrix as CSV
out_csv <- file.path(OUT_DIR, "protein_correlation_matrix_quad7.csv")
fwrite(as.data.table(cor_mat, keep.rownames = "Protein"), out_csv)
cat("Saved:", out_csv, "\n")

cat("\n=== Done ===\n")
