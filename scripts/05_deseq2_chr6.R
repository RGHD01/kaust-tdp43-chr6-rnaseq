#!/usr/bin/env Rscript
# =============================================================================
# Script: 05_deseq2_chr6.R
# Project: TDP-43 KO RNA-seq — Chromosome 6 Analysis
# Step: Differential expression analysis with DESeq2
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(tximport)
})

cat("=============================================\n")
cat(" Step 5: DESeq2 — chr6 (KO vs WT)\n")
cat("=============================================\n")

project_dir <- file.path(Sys.getenv("HOME"), "genomics_chr6")
setwd(project_dir)

txi_path    <- "counts/tximport.rds"
counts_path <- "counts/gene_counts.tsv"
meta_path   <- "counts/sample_info.tsv"
out_dir     <- "results/tables"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

meta <- read.table(meta_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
meta$condition <- factor(meta$condition, levels = c("WT", "KO"))
rownames(meta) <- meta$sample_id

cat("Samples loaded:\n")
print(meta)

if (file.exists(txi_path)) {
  cat("\nLoading tximport.rds...\n")
  txi <- readRDS(txi_path)
  dds <- DESeqDataSetFromTximport(txi, colData = meta, design = ~ condition)
  cat("Input: tximport object (", nrow(dds), " genes)\n")
} else {
  cat("\ntximport.rds not found — using gene_counts.tsv directly.\n")
  counts_mat <- read.table(
    counts_path,
    header = TRUE,
    sep = "\t",
    row.names = 1,
    check.names = FALSE
  )
  counts_mat <- round(as.matrix(counts_mat))
  counts_mat <- counts_mat[, meta$sample_id]
  dds <- DESeqDataSetFromMatrix(
    countData = counts_mat,
    colData = meta,
    design = ~ condition
  )
  cat("Input: count matrix (", nrow(dds), " genes)\n")
}

keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]

cat("After filtering (>=10 counts in >=3 samples):", nrow(dds), "genes retained\n")

cat("\nRunning DESeq2...\n")
dds <- DESeq(dds)

res <- results(
  dds,
  contrast = c("condition", "KO", "WT"),
  alpha = 0.05
)

res_df <- as.data.frame(res)
res_df <- res_df[order(res_df$padj, na.last = TRUE), ]
res_df$gene_id <- rownames(res_df)
res_df <- res_df[, c(
  "gene_id",
  "baseMean",
  "log2FoldChange",
  "lfcSE",
  "stat",
  "pvalue",
  "padj"
)]

write.csv(
  res_df,
  file = file.path(out_dir, "deseq2_results_chr6.csv"),
  row.names = FALSE
)

sig <- res_df[
  !is.na(res_df$padj) &
    res_df$padj < 0.05 &
    abs(res_df$log2FoldChange) >= 1,
]

write.csv(
  sig,
  file = file.path(out_dir, "deseq2_sig_chr6.csv"),
  row.names = FALSE
)

up <- sum(!is.na(sig$padj) & sig$log2FoldChange > 0)
down <- sum(!is.na(sig$padj) & sig$log2FoldChange < 0)

summary_text <- c(
  "=== DESeq2 Results Summary — Chr6 TDP-43 KO vs WT ===",
  paste("Total genes tested:        ", nrow(res_df)),
  paste("Significant (padj<0.05):   ", nrow(sig)),
  paste("  Upregulated in KO:       ", up),
  paste("  Downregulated in KO:     ", down),
  paste("LFC threshold applied:      |log2FC| >= 1"),
  "",
  "Output files:",
  "  results/tables/deseq2_results_chr6.csv  — all genes",
  "  results/tables/deseq2_sig_chr6.csv      — significant only",
  "  results/tables/vst_counts_chr6.tsv      — VST-normalised counts"
)

writeLines(summary_text, file.path(out_dir, "deseq2_summary_chr6.txt"))
cat(paste(summary_text, collapse = "\n"), "\n")

cat("Running variance stabilizing transformation...\n")

vsd <- varianceStabilizingTransformation(dds, blind = TRUE)

vst_mat <- assay(vsd)
vst_df <- data.frame(
  gene_id = rownames(vst_mat),
  vst_mat,
  check.names = FALSE
)

write.table(
  vst_df,
  file = file.path(out_dir, "vst_counts_chr6.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("  results/tables/vst_counts_chr6.tsv  — VST-normalised counts\n")
cat("\nStep 5 complete. Next: python scripts/06_visualisation_chr6.py\n")