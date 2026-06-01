# TDP-43 KO RNA-seq — Chromosome 6 Analysis

> **KAUST Bioinformatics Program — Stage 3, 2026**

This repository contains a complete RNA-seq analysis pipeline investigating transcriptomic changes associated with **TDP-43 knockout (KO)** in human HeLa cells, with a focused analysis on **chromosome 6 (chr6)**.

The workflow was adapted from the KAUST Academy chr11 workshop dataset and applies identical methodology to chr6 reference files.

---

## Project Overview

**TDP-43** (encoded by *TARDBP*) is an RNA-binding protein implicated in ALS and frontotemporal dementia. This study analyses RNA-seq data from TDP-43 KO and wild-type (WT) rescue samples to identify chr6-specific transcriptomic alterations associated with TDP-43 loss of function.

| Parameter | Value |
|-----------|-------|
| Dataset | GSE136366 |
| Cell line | Human HeLa cells |
| Sequencing | Paired-end Illumina HiSeq 2500, 70 bp |
| Samples | 3 KO + 3 WT replicates |
| Reference genome | GRCh38 (Ensembl release 110) |
| Chromosome focus | Chr6 |

---

## Dataset — Sample Accessions

| Sample ID | SRA Accession | Condition |
|-----------|--------------|-----------|
| KO_1 | SRR10045016 | TDP-43 Knockout Rep 1 |
| KO_2 | SRR10045017 | TDP-43 Knockout Rep 2 |
| KO_3 | SRR10045018 | TDP-43 Knockout Rep 3 |
| WT_1 | SRR10045019 | Wild-type Rescue Rep 1 |
| WT_2 | SRR10045020 | Wild-type Rescue Rep 2 |
| WT_3 | SRR10045021 | Wild-type Rescue Rep 3 |

Raw FASTQ files are available on NCBI SRA under [GSE136366](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136366).  
Reference files are from [Ensembl FTP release 110](https://ftp.ensembl.org/pub/release-110/).

---

## Analysis Workflow

```
Raw FASTQ (chr6 subset)
       │
       ▼
  01_qc_fastqc.sh        FastQC → fastp trimming → MultiQC
       │
       ▼
  02_salmon_index.sh     Build Salmon index (chr6 transcriptome)
       │
       ▼
  03_salmon_quant.sh     Pseudo-alignment quantification (all 6 samples)
       │
       ▼
  04_tximport_chr6.R     Aggregate transcript → gene level (tximport)
       │
       ▼
  05_deseq2_chr6.R       Differential expression (DESeq2, KO vs WT)
       │
       ▼
  06_visualisation_chr6.py   PCA · Volcano · MA · Heatmaps
```

---

## Repository Structure

```

kaust-tdp43-chr6-rnaseq/
├── counts/
│   ├── gene_counts.tsv       ← raw integer counts (chr6 genes × 6 samples)
│   ├── gene_tpm.tsv          ← TPM-normalised expression
│   ├── tx2gene.tsv           ← transcript-to-gene mapping (chr6 GTF)
│   ├── sample_info.tsv       ← sample metadata (condition labels)
│   └── tximport.rds          ← tximport R object for DESeq2
│
├── scripts/
│   ├── 00_setup_chr6.sh          ← download and prepare chr6 references
│   ├── 01_qc_fastqc.sh           ← FastQC + fastp + MultiQC
│   ├── 02_salmon_index_chr6.sh   ← build Salmon transcriptome index
│   ├── 03_salmon_quant_chr6.sh   ← quantify all samples
│   ├── 04_tximport_chr6.R        ← import & aggregate to gene level
│   ├── 05_deseq2_chr6.R          ← DESeq2 differential expression
│   └── 06_visualisation_chr6.py  ← generate all figures
│
├── results/
│   ├── figures/
│   │   ├── pca_ko_vs_wt.png
│   │   ├── volcano_plot.png
│   │   ├── MA_plot.png
│   │   ├── top_genes_heatmap.png
│   │   ├── sample_correlation_heatmap.png
│   │   ├── count_boxplot_distribution.png
│   │   └── library_sizes.png
│   │
│   ├── tables/
│   │   ├── deseq2_results_chr6.csv   ← full DE results
│   │   ├── deseq2_sig_chr6.csv       ← significant genes only
│   │   ├── deseq2_summary_chr6.txt
│   │   └── vst_counts_chr6.tsv
│   │
│   └── enrichment/
│
├── qc_reports/
│   ├── fastqc_raw/
│   ├── fastqc_trimmed/
│   ├── fastp/
│   └── multiqc_chr6_all.html
│
├── environment.yml
├── .gitignore
├── .gitattributes
└── README.md
```

---

## Key Results

Differential expression analysis identified genes significantly affected by TDP-43 knockout on chromosome 6.

### PCA Plot
Principal Component Analysis on VST-normalised counts — KO and WT samples cluster by condition.

![PCA Plot](results/figures/pca_ko_vs_wt.png)

### Volcano Plot
Upregulated (red) and downregulated (blue) genes in KO vs WT (padj < 0.05, |log2FC| ≥ 1).

![Volcano Plot](results/figures/volcano_plot.png)

### MA Plot
Mean expression vs log2 fold change. Significant genes shown in red.

![MA Plot](results/figures/MA_plot.png)

### Top DE Genes Heatmap
Z-score heatmap of top 30 differentially expressed chr6 genes.

![Heatmap](results/figures/top_genes_heatmap.png)

---

## Tools & Versions

| Tool | Version | Purpose |
|------|---------|---------|
| FastQC | 0.12+ | Raw read quality assessment |
| fastp | 0.23+ | Adapter trimming & quality filtering |
| MultiQC | 1.14+ | Aggregated QC report |
| Salmon | 1.10+ | Transcript quantification (pseudo-alignment) |
| tximport | 1.28+ | Transcript → gene aggregation |
| DESeq2 | 1.40+ | Differential expression analysis |
| Python | 3.10+ | Visualisation (matplotlib, seaborn, sklearn) |
| R | 4.3+ | Statistical analysis |

---

## Reproducibility

### 1. Clone and set up environment
```bash
git clone https://github.com/YOUR_USERNAME/kaust-tdp43-chr6-rnaseq.git
cd kaust-tdp43-chr6-rnaseq
conda env create -f environment.yml 
conda activate genomics   
```

### 2. Download references (chr6)
```bash
bash scripts/00_setup_chr6.sh
```

### 3. Place raw FASTQ files
Download from NCBI SRA (accessions above) into `raw_data/`.  
Files must be named: `KO_1_SRR10045016_1.fastq.gz`, `KO_1_SRR10045016_2.fastq.gz`, etc.

### 4. Run the pipeline
```bash
bash scripts/01_qc_fastqc.sh
bash scripts/02_salmon_index_chr6.sh
bash scripts/03_salmon_quant_chr6.sh
Rscript scripts/04_tximport_chr6.R
Rscript scripts/05_deseq2_chr6.R
python scripts/06_visualisation_chr6.py
```

The `counts/` directory already contains pre-computed outputs — you can start from step 5 (DESeq2) directly using the provided count files.

---

## Important Notes on Files

> **`gene_counts.tsv`**, **`gene_tpm.tsv`**, **`tx2gene.tsv`**, and all differential expression outputs were regenerated from the same **chr6 workflow**:
> * `gene_counts.tsv` — produced from the **chr6** Salmon + tximport pipeline 
> * `gene_tpm.tsv` — produced from the same **chr6** tximport run 
> * `tx2gene.tsv` — generated from the **GRCh38 chr6 GTF annotation** 
> * `deseq2_results_chr6.csv` and `deseq2_sig_chr6.csv` — generated from the corresponding **chr6 gene-level counts** 
> All count matrices, TPM matrices, transcript-to-gene mappings, and differential expression results are internally consistent and correspond to the chromosome 6 workflow described in this repository.

---

## Authors

Raghad Ahmed Alkhateeb 

Bdor Khalid Alharbi

Tala Akram Jad

Lama Mabruk Alkhuzaee


KAUST Bioinformatics Program
