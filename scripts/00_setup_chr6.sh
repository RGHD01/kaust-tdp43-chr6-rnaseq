#!/usr/bin/env bash
# =============================================================================
# Script: 00_setup_chr6.sh
# Project: TDP-43 KO RNA-seq — Chromosome 6 Analysis
# Description: Create project directories and download chr6 reference files
# Dataset: GSE136366 (SRR10045016–SRR10045021)
# Reference: Ensembl GRCh38 release 110, chromosome 6
# =============================================================================
set -euo pipefail

PROJECT_DIR="$HOME/genomics_chr6"
ENSEMBL_RELEASE=110
CHR=6

echo "=============================================="
echo " TDP-43 KO RNA-seq | Chromosome ${CHR} Setup"
echo "=============================================="

# 1. Create directory structure
echo "[1/4] Creating project directories..."
mkdir -p "${PROJECT_DIR}"/{raw_data,trimmed_data,references,logs,scripts,counts,salmon_quant}
mkdir -p "${PROJECT_DIR}"/qc_reports/{fastqc_raw,fastqc_trimmed,fastp}
mkdir -p "${PROJECT_DIR}"/results/{tables,figures,enrichment}
cd "${PROJECT_DIR}"
echo "    Done. Project root: ${PROJECT_DIR}"

# 2. Download chr6 genome FASTA
echo "[2/4] Downloading chr${CHR} genome FASTA..."
cd "${PROJECT_DIR}/references"
GENOME_FA="Homo_sapiens.GRCh38.dna.chromosome.${CHR}.fa"
if [ ! -f "${GENOME_FA}" ]; then
    wget -c "https://ftp.ensembl.org/pub/release-${ENSEMBL_RELEASE}/fasta/homo_sapiens/dna/${GENOME_FA}.gz"
    gunzip "${GENOME_FA}.gz"
    echo "    Saved: ${GENOME_FA}"
else
    echo "    Already exists — skipping."
fi

# 3. Download full GTF and extract chr6
echo "[3/4] Downloading GTF and extracting chr${CHR}..."
CHR6_GTF="Homo_sapiens.GRCh38.${ENSEMBL_RELEASE}.chr${CHR}.gtf"
FULL_GTF="Homo_sapiens.GRCh38.${ENSEMBL_RELEASE}.gtf"
if [ ! -f "${CHR6_GTF}" ]; then
    if [ ! -f "${FULL_GTF}" ]; then
        wget -c "https://ftp.ensembl.org/pub/release-${ENSEMBL_RELEASE}/gtf/homo_sapiens/${FULL_GTF}.gz"
        gunzip "${FULL_GTF}.gz"
    fi
    grep -E "^#|^${CHR}[[:space:]]" "${FULL_GTF}" > "${CHR6_GTF}"
    echo "    Saved: ${CHR6_GTF} ($(awk '$3=="gene"' ${CHR6_GTF} | wc -l) genes)"
else
    echo "    Already exists — skipping."
fi

# 4. Download cDNA and extract chr6 transcripts (for Salmon index)
echo "[4/4] Downloading cDNA transcriptome, extracting chr${CHR}..."
TRANS="transcriptome_chr${CHR}.fa"
if [ ! -f "${TRANS}" ]; then
    CDNA_GZ="Homo_sapiens.GRCh38.cdna.all.fa.gz"
    [ ! -f "${CDNA_GZ}" ] && wget -c "https://ftp.ensembl.org/pub/release-${ENSEMBL_RELEASE}/fasta/homo_sapiens/cdna/${CDNA_GZ}"
    gunzip -c "${CDNA_GZ}" | awk "/^>/ {keep = /chromosome:GRCh38:${CHR}:/} keep" > "${TRANS}"
    echo "    Saved: ${TRANS} ($(grep -c '^>' ${TRANS}) transcripts)"
else
    echo "    Already exists — skipping."
fi

echo ""
echo "Setup complete. Next: bash scripts/01_qc_fastqc.sh"
