#!/usr/bin/env bash
# =============================================================================
# Script: 03_salmon_quant_chr6.sh
# Project: TDP-43 KO RNA-seq — Chromosome 6 Analysis
# Step: Quantify all 6 samples with Salmon pseudo-alignment
# Input:  trimmed_data/*_SRR*.trimmed.fastq.gz
#         references/salmon_index_chr6/
# Output: salmon_quant/{KO_1..3, WT_1..3}/quant.sf
# =============================================================================
set -euo pipefail

export LANG=C.UTF-8
export LC_ALL=C.UTF-8

PROJECT_DIR="$HOME/genomics_chr6"
cd "${PROJECT_DIR}"
source ~/miniconda3/etc/profile.d/conda.sh
conda activate genomics


INDEX="references/salmon_index_chr6"
THREADS=4

SAMPLES="KO_1_SRR10045016 KO_2_SRR10045017 KO_3_SRR10045018
         WT_1_SRR10045019 WT_2_SRR10045020 WT_3_SRR10045021"

echo "=============================================="
echo " Step 3: Salmon Quantification (chr6)"
echo "=============================================="

# Validate index
if [ ! -d "${INDEX}" ]; then
    echo "ERROR: Salmon index not found at ${INDEX}"
    echo "       Run 02_salmon_index_chr6.sh first."
    exit 1
fi

# Quantify each sample
for SAMPLE in $SAMPLES; do
    SHORT=$(echo "${SAMPLE}" | cut -d'_' -f1,2)
    OUT="salmon_quant/${SHORT}"

    if [ -f "${OUT}/quant.sf" ]; then
        echo "    ${SHORT}: already quantified — skipping."
        continue
    fi

    echo "    Quantifying ${SHORT}..."
    salmon quant \
        -i "${INDEX}" \
        -l A \
        -1 trimmed_data/${SAMPLE}_1.trimmed.fastq.gz \
        -2 trimmed_data/${SAMPLE}_2.trimmed.fastq.gz \
        -o "${OUT}" \
        --threads ${THREADS} \
        --validateMappings \
        --gcBias \
        --seqBias \
        2>> logs/salmon_chr6.log

    RATE=$(grep "Mapping rate" "${OUT}/logs/salmon_quant.log" | awk '{print $NF}')
    echo "    ${SHORT}: mapping rate = ${RATE}"
done

# Summary of mapping rates
echo ""
echo "=== Mapping Rate Summary ==="
for dir in salmon_quant/*/; do
    SAMPLE=$(basename "${dir}")
    LOG="${dir}logs/salmon_quant.log"
    if [ -f "${LOG}" ]; then
        RATE=$(grep "Mapping rate" "${LOG}" | awk '{print $NF}')
        echo "  ${SAMPLE}: ${RATE}"
    fi
done

# Validate all quant.sf files exist
echo ""
echo "=== Output Validation ==="
MISSING=0
for SAMPLE in $SAMPLES; do
    SHORT=$(echo "${SAMPLE}" | cut -d'_' -f1,2)
    if [ -f "salmon_quant/${SHORT}/quant.sf" ]; then
        LINES=$(wc -l < "salmon_quant/${SHORT}/quant.sf")
        echo "  [OK] ${SHORT}/quant.sf  (${LINES} transcripts)"
    else
        echo "  [MISSING] ${SHORT}/quant.sf"
        MISSING=$((MISSING + 1))
    fi
done

if [ "${MISSING}" -gt 0 ]; then
    echo "WARNING: ${MISSING} sample(s) failed. Check logs/salmon_chr6.log"
    exit 1
fi

echo ""
echo "Quantification complete. Next: Rscript scripts/04_tximport_chr6.R"
