# =============================================================
# DESeq2 Differential Expression Analysis
# =============================================================
# This script takes the raw count matrix from featureCounts and:
#   1. Normalizes for library size differences between samples
#   2. Estimates gene-wise dispersion (biological variability)
#   3. Fits a negative binomial model per gene
#   4. Tests for significant differences between conditions
#   5. Adjusts p-values for multiple testing (Benjamini-Hochberg)
#   6. Generates publication-quality visualizations
#
# WHY NEGATIVE BINOMIAL (not t-test)?
#   RNA-seq counts are not normally distributed. They're discrete
#   (integers), often zero-inflated, and their variance depends
#   on their mean (overdispersed). The negative binomial model
#   accounts for all of this. DESeq2 also "shrinks" dispersion
#   estimates for genes with few reads, borrowing information
#   across genes — this is what makes it work with small sample
#   sizes like ours (n=2 per condition).
# =============================================================

suppressPackageStartupMessages({
    library(DESeq2)
    library(ggplot2)
    library(pheatmap)
    library(ggrepel)
    library(dplyr)
})

# ---- Parse command-line arguments ----
args <- commandArgs(trailingOnly = TRUE)
parse_arg <- function(flag) {
    idx <- which(args == flag)
    if (length(idx) == 0) stop(paste("Missing argument:", flag))
    args[idx + 1]
}

counts_file   <- parse_arg("--counts")
samples_file  <- parse_arg("--samples")
contrast_col  <- parse_arg("--contrast_col")
numerator     <- parse_arg("--numerator")
denominator   <- parse_arg("--denominator")
alpha         <- as.numeric(parse_arg("--alpha"))
lfc_threshold <- as.numeric(parse_arg("--lfc"))
outdir        <- parse_arg("--outdir")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

cat("=== DESeq2 Analysis Starting ===\n")

# ---- 1. Load count matrix ----
# featureCounts output has metadata columns before the counts.
# Columns: Geneid, Chr, Start, End, Strand, Length, then one column per BAM.
raw <- read.delim(counts_file, comment.char = "#")

# Extract just the count columns (columns 7 onward)
count_matrix <- as.matrix(raw[, 7:ncol(raw)])
rownames(count_matrix) <- raw$Geneid

# Clean up column names (featureCounts uses full BAM paths)
# e.g., "results.aligned.SRR1039508.bam" → "SRR1039508"
colnames(count_matrix) <- gsub(".*\\.", "", gsub("\\.bam$", "", colnames(count_matrix)))

cat("Count matrix dimensions:", nrow(count_matrix), "genes x",
    ncol(count_matrix), "samples\n")

# ---- 2. Load sample metadata ----
col_data <- read.delim(samples_file)
rownames(col_data) <- col_data$sample_id

# Ensure sample order matches count matrix columns
col_data <- col_data[colnames(count_matrix), ]
col_data[[contrast_col]] <- factor(col_data[[contrast_col]],
                                    levels = c(denominator, numerator))

cat("Conditions:", levels(col_data[[contrast_col]]), "\n")

# ---- 3. Create DESeqDataSet ----
design_formula <- as.formula(paste("~", contrast_col))
dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData   = col_data,
    design    = design_formula
)

# Pre-filter: remove genes with < 10 total reads across all samples
# This reduces multiple testing burden and speeds computation
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]
cat("Genes after filtering:", nrow(dds), "\n")

# ---- 4. Run DESeq2 ----
# This single function call does:
#   a) Estimate size factors (normalize for sequencing depth)
#   b) Estimate dispersions (model biological variability)
#   c) Fit negative binomial GLM and run Wald test
dds <- DESeq(dds)

# ---- 5. Extract results ----
res <- results(dds,
               contrast = c(contrast_col, numerator, denominator),
               alpha = alpha)

# Apply log2FC shrinkage (apeglm) for better effect size estimates
# This shrinks noisy LFC estimates from low-count genes toward zero
res_shrunk <- lfcShrink(dds,
                         contrast = c(contrast_col, numerator,
                                       denominator),
                         type = "normal",
                         res = res)

# Convert to data frame and save
res_df <- as.data.frame(res_shrunk) %>%
    tibble::rownames_to_column("gene_id") %>%
    arrange(padj)

write.csv(res_df, file.path(outdir, "deseq2_results.csv"),
          row.names = FALSE)

# Summary statistics
n_sig <- sum(res_df$padj < alpha, na.rm = TRUE)
n_up  <- sum(res_df$padj < alpha & res_df$log2FoldChange > lfc_threshold,
             na.rm = TRUE)
n_down <- sum(res_df$padj < alpha & res_df$log2FoldChange < -lfc_threshold,
              na.rm = TRUE)
cat(sprintf("\nSignificant genes (padj < %g): %d\n", alpha, n_sig))
cat(sprintf("  Upregulated   (LFC > %g):  %d\n", lfc_threshold, n_up))
cat(sprintf("  Downregulated (LFC < -%g): %d\n", lfc_threshold, n_down))

# ---- 6. Visualizations ----

# --- Volcano Plot ---
# X-axis: log2 fold change (effect size)
# Y-axis: -log10(adjusted p-value) (statistical significance)
# Each dot is a gene. Colored dots are significant + large effect.
volcano_df <- res_df %>%
    mutate(
        sig = case_when(
            padj < alpha & log2FoldChange >  lfc_threshold ~ "Up",
            padj < alpha & log2FoldChange < -lfc_threshold ~ "Down",
            TRUE ~ "NS"
        ),
        label = ifelse(padj < 1e-10 & abs(log2FoldChange) > 2,
                        gene_id, NA)
    )

p_volcano <- ggplot(volcano_df,
                     aes(x = log2FoldChange, y = -log10(padj),
                         color = sig)) +
    geom_point(alpha = 0.5, size = 1.2) +
    scale_color_manual(values = c("Up" = "#D85A30", "Down" = "#185FA5",
                                   "NS" = "grey60")) +
    geom_vline(xintercept = c(-lfc_threshold, lfc_threshold),
               linetype = "dashed", alpha = 0.5) +
    geom_hline(yintercept = -log10(alpha),
               linetype = "dashed", alpha = 0.5) +
    geom_text_repel(aes(label = label), size = 2.5,
                     max.overlaps = 15, show.legend = FALSE) +
    labs(title = "Volcano plot: treated vs untreated",
         x = "Log2 fold change",
         y = "-Log10 adjusted p-value",
         color = "Status") +
    theme_minimal(base_size = 12) +
    theme(legend.position = "top")

ggsave(file.path(outdir, "volcano_plot.png"), p_volcano,
       width = 8, height = 6, dpi = 300)

# --- MA Plot ---
# X-axis: mean expression (baseMean)
# Y-axis: log2 fold change
# Shows whether fold change depends on expression level
ma_df <- res_df %>%
    mutate(sig = padj < alpha & !is.na(padj))

p_ma <- ggplot(ma_df, aes(x = log10(baseMean + 1),
                            y = log2FoldChange, color = sig)) +
    geom_point(alpha = 0.4, size = 0.8) +
    scale_color_manual(values = c("TRUE" = "#D85A30", "FALSE" = "grey60"),
                        labels = c("TRUE" = "Significant", "FALSE" = "NS")) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
    labs(title = "MA plot", x = "Log10 mean expression",
         y = "Log2 fold change", color = "") +
    theme_minimal(base_size = 12)

ggsave(file.path(outdir, "ma_plot.png"), p_ma,
       width = 8, height = 6, dpi = 300)

# --- Heatmap of top 50 DE genes ---
# Variance-stabilized counts for visualization (not raw counts!)
vsd <- vst(dds, blind = FALSE)

top_genes <- head(res_df$gene_id[!is.na(res_df$padj)], 50)
mat <- assay(vsd)[top_genes, ]
mat <- mat - rowMeans(mat)  # center rows (show relative change)

anno_col <- data.frame(condition = col_data[[contrast_col]])
rownames(anno_col) <- colnames(mat)

png(file.path(outdir, "heatmap_top50.png"), width = 800, height = 1000,
    res = 150)
pheatmap(mat,
         annotation_col = anno_col,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         show_rownames = TRUE,
         fontsize_row = 7,
         main = "Top 50 differentially expressed genes")
dev.off()

# --- PCA Plot ---
# Shows sample-level clustering. Treated samples should cluster
# apart from untreated, confirming the biological effect.
pca_data <- plotPCA(vsd, intgroup = contrast_col, returnData = TRUE)
pct_var <- round(100 * attr(pca_data, "percentVar"))

p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2,
                                color = .data[[contrast_col]])) +
    geom_point(size = 4) +
    labs(title = "PCA: sample clustering",
         x = paste0("PC1 (", pct_var[1], "% variance)"),
         y = paste0("PC2 (", pct_var[2], "% variance)")) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "top")

ggsave(file.path(outdir, "pca_plot.png"), p_pca,
       width = 7, height = 5, dpi = 300)

cat("\n=== DESeq2 Analysis Complete ===\n")
cat("Results written to:", outdir, "\n")