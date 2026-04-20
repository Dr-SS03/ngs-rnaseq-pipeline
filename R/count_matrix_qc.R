# =============================================================================
# count_matrix_qc.R
# Post-alignment count matrix exploration and quality assessment.
#
# Inputs : data/counts/all_samples_counts_clean.txt  (featureCounts output)
# Outputs: QC plots saved to qc/count_qc/
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
  library(scales)
})

# ─────────────────────────────────────────────
# 0. Setup
# ─────────────────────────────────────────────
BASE_DIR <- here::here()   # project root
COUNT_FILE <- file.path(BASE_DIR, "data/counts/all_samples_counts_clean.txt")
OUT_DIR    <- file.path(BASE_DIR, "qc/count_qc")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== Count Matrix QC ===\n")
cat("Input :", COUNT_FILE, "\n")
cat("Output:", OUT_DIR,    "\n\n")

# ─────────────────────────────────────────────
# 1. Load featureCounts output
# ─────────────────────────────────────────────
# featureCounts format: skip 1 comment line, then header
raw <- read.table(COUNT_FILE, header = TRUE, skip = 1,
                  sep = "\t", check.names = FALSE)

# Separate gene metadata from count columns
meta_cols  <- c("Geneid", "Chr", "Start", "End", "Strand", "Length",
                "gene_name", "gene_type")
meta_cols  <- intersect(meta_cols, colnames(raw))
count_cols <- setdiff(colnames(raw), meta_cols)

gene_meta  <- raw[, meta_cols, drop = FALSE]
counts     <- as.matrix(raw[, count_cols])
rownames(counts) <- raw$Geneid

# Clean up column names (remove path remnants if any)
colnames(counts) <- sub(".*/(SRR[0-9]+).*", "\\1", colnames(counts))
colnames(counts) <- sub("_Aligned.sortedByCoord.out.bam", "", colnames(counts))

cat(sprintf("Genes    : %d\n", nrow(counts)))
cat(sprintf("Samples  : %d\n", ncol(counts)))
cat(sprintf("Samples  : %s\n\n", paste(colnames(counts), collapse = ", ")))

# ─────────────────────────────────────────────
# 2. Sample metadata
# ─────────────────────────────────────────────
sample_info <- data.frame(
  sample_id = c("SRR1039508","SRR1039509","SRR1039510","SRR1039511",
                "SRR1039512","SRR1039513","SRR1039514","SRR1039515"),
  cell_line = c("N61311","N61311","N052611","N052611",
                "N080611","N080611","N061011","N061011"),
  treatment = c("untreated","dexamethasone","untreated","dexamethasone",
                "untreated","dexamethasone","untreated","dexamethasone"),
  stringsAsFactors = FALSE
) %>%
  mutate(treatment = factor(treatment, levels = c("untreated","dexamethasone")))

rownames(sample_info) <- sample_info$sample_id

# ─────────────────────────────────────────────
# 3. Library size (total counts per sample)
# ─────────────────────────────────────────────
lib_sizes <- data.frame(
  sample    = colnames(counts),
  lib_size  = colSums(counts),
  treatment = sample_info[colnames(counts), "treatment"]
)

p_libsize <- ggplot(lib_sizes, aes(x = reorder(sample, -lib_size),
                                    y = lib_size / 1e6,
                                    fill = treatment)) +
  geom_col(width = 0.7, colour = "white") +
  scale_fill_manual(values = c("untreated" = "#4e9af1",
                                "dexamethasone" = "#e05c3a")) +
  labs(title    = "Library Sizes per Sample",
       subtitle = "GSE52778 — Himes et al. 2014",
       x = "Sample", y = "Total Counts (millions)",
       fill = "Treatment") +
  theme_classic(base_size = 13) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(OUT_DIR, "library_sizes.png"), p_libsize,
       width = 8, height = 5, dpi = 200)
cat("Saved: library_sizes.png\n")

# ─────────────────────────────────────────────
# 4. Detected genes per sample (count > 0)
# ─────────────────────────────────────────────
detected <- data.frame(
  sample    = colnames(counts),
  n_genes   = colSums(counts > 0),
  treatment = sample_info[colnames(counts), "treatment"]
)

p_detected <- ggplot(detected, aes(x = reorder(sample, -n_genes),
                                    y = n_genes,
                                    fill = treatment)) +
  geom_col(width = 0.7, colour = "white") +
  scale_fill_manual(values = c("untreated" = "#4e9af1",
                                "dexamethasone" = "#e05c3a")) +
  scale_y_continuous(labels = comma) +
  labs(title    = "Number of Detected Genes per Sample (count > 0)",
       subtitle = "GSE52778 — Himes et al. 2014",
       x = "Sample", y = "Detected Genes",
       fill = "Treatment") +
  theme_classic(base_size = 13) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(OUT_DIR, "detected_genes.png"), p_detected,
       width = 8, height = 5, dpi = 200)
cat("Saved: detected_genes.png\n")

# ─────────────────────────────────────────────
# 5. Sample-to-sample correlation heatmap
#    (using log2 CPM to stabilize variance)
# ─────────────────────────────────────────────
# Compute CPM
cpm <- sweep(counts, 2, colSums(counts) / 1e6, FUN = "/")
log2cpm <- log2(cpm + 0.5)

# Keep only expressed genes (CPM > 0.5 in at least 4 samples)
keep <- rowSums(cpm > 0.5) >= 4
cat(sprintf("Expressed genes (CPM>0.5 in ≥4 samples): %d\n", sum(keep)))

# Sample correlation matrix
cor_mat <- cor(log2cpm[keep, ], method = "pearson")

# Annotation for heatmap
annot <- sample_info[colnames(cor_mat), c("treatment", "cell_line")]
annot_colors <- list(
  treatment = c("untreated" = "#4e9af1", "dexamethasone" = "#e05c3a"),
  cell_line = setNames(brewer.pal(4, "Set2"),
                       c("N61311","N052611","N080611","N061011"))
)

png(file.path(OUT_DIR, "sample_correlation_heatmap.png"),
    width = 700, height = 600, res = 130)
pheatmap(cor_mat,
         annotation_col  = annot,
         annotation_row  = annot,
         annotation_colors = annot_colors,
         color           = colorRampPalette(c("#2166AC","white","#B2182B"))(100),
         breaks          = seq(0.85, 1.0, length.out = 101),
         display_numbers = TRUE,
         number_format   = "%.3f",
         fontsize         = 10,
         main            = "Sample-to-Sample Pearson Correlation (log2 CPM)")
dev.off()
cat("Saved: sample_correlation_heatmap.png\n")

# ─────────────────────────────────────────────
# 6. PCA plot
# ─────────────────────────────────────────────
pca <- prcomp(t(log2cpm[keep, ]), scale. = TRUE)
pct_var <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)

pca_df <- as.data.frame(pca$x[, 1:2]) %>%
  tibble::rownames_to_column("sample_id") %>%
  left_join(sample_info, by = "sample_id")

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2,
                              colour = treatment,
                              shape  = cell_line,
                              label  = sample_id)) +
  geom_point(size = 5, alpha = 0.9) +
  ggrepel::geom_text_repel(size = 3.5, show.legend = FALSE) +
  scale_colour_manual(values = c("untreated" = "#4e9af1",
                                  "dexamethasone" = "#e05c3a")) +
  labs(title    = "PCA — log2 CPM (expressed genes)",
       subtitle = "GSE52778 — Himes et al. 2014",
       x = paste0("PC1 (", pct_var[1], "% variance)"),
       y = paste0("PC2 (", pct_var[2], "% variance)"),
       colour = "Treatment", shape = "Cell Line") +
  theme_classic(base_size = 13)

ggsave(file.path(OUT_DIR, "pca_plot.png"), p_pca,
       width = 7, height = 6, dpi = 200)
cat("Saved: pca_plot.png\n")

# ─────────────────────────────────────────────
# 7. Summary statistics table
# ─────────────────────────────────────────────
summary_df <- lib_sizes %>%
  left_join(detected, by = c("sample", "treatment")) %>%
  left_join(sample_info[, c("sample_id","cell_line")],
            by = c("sample" = "sample_id")) %>%
  select(sample, cell_line, treatment, lib_size, n_genes)

write.csv(summary_df,
          file.path(OUT_DIR, "count_qc_summary.csv"),
          row.names = FALSE)

cat("\n=== Count QC Summary ===\n")
print(summary_df)

cat("\n=== Count Matrix QC Complete ===\n")
cat("All plots saved to:", OUT_DIR, "\n")
cat("Next: Run the DESeq2 analysis →",
    "https://github.com/Dr-SS03/bulk-rnaseq-deseq2-analysis\n")
