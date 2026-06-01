#!/usr/bin/env bash
# =============================================================================
# Script: 02_salmon_index_chr6.sh
# Project: TDP-43 KO RNA-seq — Chromosome 6 Analysis
# Step: Build Salmon index from chr6 transcriptome
# Input:  references/transcriptome_chr6.fa
# Output: references/salmon_index_chr6/
# =============================================================================
set -euo pipefail
export LANG=en_US.UTF-8
export LC_ALL=en_US.UTF-8

PROJECT_DIR="$HOME/genomics_chr6"
cd "${PROJECT_DIR}"

source ~/miniconda3/etc/profile.d/conda.sh
conda activate genomics

TRANSCRIPTOME="references/transcriptome_chr6.fa"
INDEX_DIR="references/salmon_index_chr6"

echo "=============================================="
echo " Step 2: Build Salmon Index (chr6)"
echo "=============================================="

# Validate input
if [ ! -f "${TRANSCRIPTOME}" ]; then
    echo "ERROR: Transcriptome not found: ${TRANSCRIPTOME}"
    echo "       Run 00_setup_chr6.sh first."
    exit 1
fi

echo "Transcripts to index: $(grep -c '^>' ${TRANSCRIPTOME})"

# Build index
if [ -d "${INDEX_DIR}" ]; then
    echo "Index already exists at ${INDEX_DIR} — skipping rebuild."
    echo "Delete the directory and rerun to force rebuild."
else
    echo "Building Salmon index (this takes 1-3 min)..."
    salmon index \
        -t "${TRANSCRIPTOME}" \
        -i "${INDEX_DIR}" \
        --threads 4
    echo "Index built: ${INDEX_DIR}"
fi

# Verify
echo "Index files:"
ls -lh "${INDEX_DIR}/" | head -10

echo ""
echo "Indexing complete. Next: bash scripts/03_salmon_quant_chr6.sh"
