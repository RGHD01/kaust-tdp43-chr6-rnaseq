#!/usr/bin/env bash
# =============================================================================
# Script: 01_qc_fastqc.sh
# Project: TDP-43 KO RNA-seq — Chromosome 6 Analysis
# Step: Quality Control — FastQC on raw reads + fastp trimming + MultiQC
# Input:  raw_data/KO_*/WT_*_SRR*.fastq.gz   (12 files, paired-end)
# Output: qc_reports/fastqc_raw/
#         qc_reports/fastqc_trimmed/
#         qc_reports/fastp/
#         trimmed_data/*.trimmed.fastq.gz
# =============================================================================
set -euo pipefail

PROJECT_DIR="$HOME/genomics_chr6"
cd "${PROJECT_DIR}"
source ~/miniconda3/etc/profile.d/conda.sh
conda activate genomics

SAMPLES="KO_1_SRR10045016 KO_2_SRR10045017 KO_3_SRR10045018
         WT_1_SRR10045019 WT_2_SRR10045020 WT_3_SRR10045021"

echo "=============================================="
echo " Step 1: Quality Control (chr6 project)"
echo "=============================================="

# ── Part A: FastQC on raw reads ───────────────────────────────────────────────
echo "[A] Running FastQC on raw reads..."
fastqc raw_data/*.fastq.gz \
    -o qc_reports/fastqc_raw \
    --threads 4
echo "    Done. Reports in: qc_reports/fastqc_raw/"

# ── Part B: fastp trimming ────────────────────────────────────────────────────
echo "[B] Trimming reads with fastp..."
for SAMPLE in $SAMPLES; do
    SHORT=$(echo "${SAMPLE}" | cut -d'_' -f1,2)
    echo "    Processing ${SHORT}..."
    fastp \
        --in1  raw_data/${SAMPLE}_1.fastq.gz \
        --in2  raw_data/${SAMPLE}_2.fastq.gz \
        --out1 trimmed_data/${SAMPLE}_1.trimmed.fastq.gz \
        --out2 trimmed_data/${SAMPLE}_2.trimmed.fastq.gz \
        --qualified_quality_phred 20 \
        --length_required 36 \
        --detect_adapter_for_pe \
        --overrepresentation_analysis \
        --thread 4 \
        --json qc_reports/fastp/${SHORT}.json \
        --html qc_reports/fastp/${SHORT}.html \
        2>> logs/fastp.log
done
echo "    Done. Trimmed reads in: trimmed_data/"

# ── Part C: FastQC on trimmed reads ───────────────────────────────────────────
echo "[C] Running FastQC on trimmed reads..."
fastqc trimmed_data/*.fastq.gz \
    -o qc_reports/fastqc_trimmed \
    --threads 4
echo "    Done."

# ── Part D: MultiQC summary ───────────────────────────────────────────────────
echo "[D] Generating MultiQC report..."
multiqc qc_reports/ \
    -o qc_reports \
    -n multiqc_chr6_all \
    --force
echo "    Done. Open: qc_reports/multiqc_chr6_all.html"

echo ""
echo "QC complete. Next: bash scripts/02_salmon_index_chr6.sh"
