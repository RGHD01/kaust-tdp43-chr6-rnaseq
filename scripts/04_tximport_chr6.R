#!/usr/bin/env Rscript
# =============================================================================
# Script: 04_tximport_chr6.R
# Project: TDP-43 KO RNA-seq — Chromosome 6 Analysis
# Step: Import Salmon quantifications and aggregate to gene level
# =============================================================================

suppressPackageStartupMessages({
  library(tximport)
  library(GenomicFeatures)
  library(txdbmaker)
})

cat("=============================================\n")
cat(" Step 4: tximport — chr6\n")
cat("=============================================\n")

# ── Paths ────────────────────────────────────────────────────────────────────
project_dir <- file.path(Sys.getenv("HOME"), "genomics_chr6")
setwd(project_dir)

gtf_file    <- "references/Homo_sapiens.GRCh38.110.chr6.gtf"
salmon_dir  <- "salmon_quant"
out_dir     <- "counts"
dir.create(out_dir, showWarnings = FALSE)

# ── Sample info ───────────────────────────────────────────────────────────────
samples <- data.frame(
  sample_id = c("KO_1", "KO_2", "KO_3", "WT_1", "WT_2", "WT_3"),
  condition = c("KO",   "KO",   "KO",   "WT",   "WT",   "WT"),
  stringsAsFactors = FALSE
)

quant_files <- file.path(salmon_dir, samples$sample_id, "quant.sf")
names(quant_files) <- samples$sample_id

missing <- quant_files[!file.exists(quant_files)]
if (length(missing) > 0) {
  stop("Missing quant.sf files:\n", paste(missing, collapse = "\n"),
       "\nRun 03_salmon_quant_chr6.sh first.")
}
cat("All 6 quant.sf files found.\n")

# ── Build tx2gene from chr6 GTF ──────────────────────────────────────────────
cat("Building tx2gene from chr6 GTF...\n")
if (!file.exists(gtf_file)) {
  stop("GTF not found: ", gtf_file,
       "\nRun 00_setup_chr6.sh to download it.")
}

txdb <- txdbmaker::makeTxDbFromGFF(gtf_file, format = "gtf")

k <- keys(txdb, keytype = "TXNAME")

tx2gene <- AnnotationDbi::select(
  txdb,
  keys = k,
  columns = "GENEID",
  keytype = "TXNAME"
)

colnames(tx2gene) <- c("transcript_id", "gene_id")
tx2gene <- tx2gene[!is.na(tx2gene$gene_id), ]
tx2gene <- unique(tx2gene)

write.table(
  tx2gene,
  file = file.path(out_dir, "tx2gene.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("  tx2gene: ", nrow(tx2gene), " transcript-gene pairs\n")
cat("  Unique genes: ", length(unique(tx2gene$gene_id)), "\n")

# ── Run tximport ──────────────────────────────────────────────────────────────
cat("Running tximport (gene-level aggregation)...\n")

txi <- tximport(
  quant_files,
  type = "salmon",
  tx2gene = tx2gene,
  ignoreTxVersion = TRUE,
  countsFromAbundance = "no"
)

cat("  Genes quantified: ", nrow(txi$counts), "\n")

# ── Export outputs ────────────────────────────────────────────────────────────
cat("Writing output files to counts/...\n")

counts_mat <- round(txi$counts)
counts_df <- data.frame(
  gene_id = rownames(counts_mat),
  counts_mat,
  check.names = FALSE
)

write.table(
  counts_df,
  file = file.path(out_dir, "gene_counts.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

tpm_mat <- txi$abundance
tpm_df <- data.frame(
  gene_id = rownames(tpm_mat),
  tpm_mat,
  check.names = FALSE
)

write.table(
  tpm_df,
  file = file.path(out_dir, "gene_tpm.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  samples,
  file = file.path(out_dir, "sample_info.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

saveRDS(txi, file = file.path(out_dir, "tximport.rds"))

cat("Output files:\n")
cat("  counts/gene_counts.tsv  — ", nrow(counts_mat), " genes x ",
    ncol(counts_mat), " samples\n")
cat("  counts/gene_tpm.tsv     — ", nrow(tpm_mat), " genes\n")
cat("  counts/tx2gene.tsv      — ", nrow(tx2gene), " rows\n")
cat("  counts/sample_info.tsv  — ", nrow(samples), " samples\n")
cat("  counts/tximport.rds     — tximport object\n")

cat("\nStep 4 complete. Next: Rscript scripts/05_deseq2_chr6.R\n")