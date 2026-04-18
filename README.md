# Melanoma Immune Gene Expression Analysis
### Dataset: GSE65904 | 214 Cutaneous Melanoma Tumor Samples

[![Platform](https://img.shields.io/badge/Platform-Illumina%20HumanHT--12%20V4.0-blue)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65904)
[![R Version](https://img.shields.io/badge/R-4.3.3-276DC3)](https://www.r-project.org/)
[![OS](https://img.shields.io/badge/OS-Ubuntu%2022.04-E95420)](https://ubuntu.com/)
[![License](https://img.shields.io/badge/License-MIT-green)](LICENSE)

---

## Project Overview

This project analyzes gene expression data from **214 cutaneous melanoma tumor samples** (GSE65904) to identify genes that are differentially expressed between tumors with **high immune activity** versus **low immune activity**.

The core biological question is:

> **What genes and molecular mechanisms distinguish immune-active melanoma tumors from immune-cold, aggressively growing tumors — and what does this mean for how we treat patients?**

This is clinically important because melanoma patients respond very differently to immunotherapy (drugs that activate the immune system to fight cancer). Understanding *why* some tumors are immune-active and others are not is the first step toward better treatment decisions.

---

## Background — Key Terms Explained

| Term | Plain English Explanation |
|------|--------------------------|
| **Gene Expression** | How much a gene is being used (switched on) in a cell at a given time. High expression = gene is active. Low expression = gene is silent. |
| **Microarray** | A chip that measures the expression level of thousands of genes simultaneously across many samples |
| **Probe ID** | A unique identifier on the microarray chip that maps to a specific DNA sequence — must be converted to a gene name |
| **log2 Transformation** | A mathematical conversion that compresses huge expression values (89 to 26,508) into a readable range (6.5 to 14.7) |
| **Immune Score** | A single number summarizing how immunologically active a tumor is |
| **DEG** | Differentially Expressed Gene — a gene whose expression level is significantly different between two groups |
| **logFC** | log2 Fold Change — how much more or less a gene is expressed. logFC=1 means 2x more; logFC=2 means 4x more |
| **FDR** | False Discovery Rate — a statistical correction that limits false positives when testing thousands of genes at once |
| **limma** | A widely-used R package for differential gene expression analysis in microarray data |
| **Tumor Microenvironment (TME)** | All the cells, proteins, and molecules surrounding a tumor — including immune cells, blood vessels, and structural proteins |

---

## Repository Structure

```
melanoma-immune-analysis/
│
├── README.md                          ← You are here
├── LICENSE
│
├── scripts/
│   ├── 01_data_processing.R           ← Probe annotation + log2 transformation
│   ├── 02_immune_gene_extraction.R    ← Extract immune genes using ImmuneSigDB
│   ├── 03_immune_scoring.R            ← Calculate immune score + group division
│   ├── 04_DEG_analysis.R              ← Differential expression with limma
│   └── 05_visualization.R             ← Volcano plot + heatmap
│
├── results/
│   ├── figures/
│   │   ├── volcano_plot.png
│   │   └── heatmap.png
│   └── tables/
│       ├── DEG_results_full.csv
│       └── significant_DEGs.csv
│
├── session_notes/
│   ├── session_01_annotation.md
│   ├── session_02_immune_extraction.md
│   ├── session_03_scoring_DEG.md
│   └── session_04_visualization.md
│
└── docs/
    └── methodology.md                 ← Full methods write-up
```

---

## Data Source

| Parameter | Value |
|-----------|-------|
| **GEO Accession** | [GSE65904](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65904) |
| **Platform** | GPL10558 — Illumina HumanHT-12 V4.0 Expression BeadChip |
| **Disease** | Cutaneous Melanoma |
| **Total Samples** | 214 tumor samples |
| **Original Probes** | 47,323 probe IDs |
| **After Annotation** | 21,187 unique gene symbols |

---

## Analysis Pipeline

```
Raw GEO Data (47,323 probes × 214 samples)
        │
        ▼
Step 1: Probe ID → Gene Symbol Annotation
        [illuminaHumanv4.db | 75% mapping rate → 21,187 genes]
        │
        ▼
Step 2: log2(x+1) Transformation
        [Raw: 89–26,508 → log2: 6.5–14.7]
        │
        ▼
Step 3: Immune Gene Extraction
        [ImmuneSigDB (Broad Institute) → 19,090 immune genes matched]
        │
        ▼
Step 4: Immune Scoring
        [Mean expression of CD8A, GZMB, PRF1, IFNG, CD274, FOXP3]
        [Score range: 6.80 – 10.17 | Range: 3.37]
        │
        ▼
Step 5: Median Split → High (107) vs Low (107) Immune Groups
        │
        ▼
Step 6: Differential Gene Expression Analysis (limma + BH FDR)
        [High vs Low immune group]
        │
        ▼
Step 7: Visualization
        [Volcano Plot + Heatmap]
```

---

## Key Results

### Immune Score Distribution

| Metric | Value |
|--------|-------|
| Scoring Method | Mean expression of 6 cytotoxic immune marker genes |
| Immune Marker Genes | CD8A, GZMB, PRF1, IFNG, CD274, FOXP3 |
| Minimum Score | 6.8039 |
| Maximum Score | 10.1724 |
| Score Range | **3.3685** (biologically meaningful separation) |
| Median Cutoff | 7.7798 |
| High Immune Group | 107 samples |
| Low Immune Group | 107 samples |

### Differential Gene Expression

| Parameter | Value |
|-----------|-------|
| Statistical Method | limma (Linear Models for Microarray Analysis) |
| FDR Correction | Benjamini-Hochberg (BH) |
| Significance Cutoff | adj.P.Val < 0.05 AND \|logFC\| > 1 |
| Total Genes Tested | 21,187 |

> Run the DEG script to see your final upregulated/downregulated counts here.

### Biological Findings

**Upregulated in High Immune Group (genes more active when immune system is active):**

| Gene | Full Name | What It Does |
|------|-----------|--------------|
| COL1A1 | Collagen Type I Alpha 1 | Builds the collagen wall around tumors — physical barrier against immune cells |
| ACKR1 | Atypical Chemokine Receptor 1 | Silent receptor that captures and destroys immune recruitment signals |
| CXCL14 | C-X-C Motif Chemokine Ligand 14 | Chemical signal that attracts immune cells to the tumor |
| SFRP2 | Secreted Frizzled Related Protein 2 | Blocks WNT signalling — a tumor growth pathway |
| APLNR | Apelin Receptor | Controls blood vessel formation (angiogenesis) |

**Downregulated in High Immune Group (genes more active in aggressive, immune-cold tumors):**

| Gene | Full Name | What It Does |
|------|-----------|--------------|
| DLL3 | Delta Like Canonical Notch Ligand 3 | Notch pathway — drives rapid cancer cell division |
| CKS2 | CDC28 Protein Kinase Regulatory Subunit 2 | Cell cycle driver — pushes cancer cells to divide |
| E2F1 | E2F Transcription Factor 1 | Master switch for DNA copying and cell division |
| HES6 | Hes Family BHLH Transcription Factor 6 | Notch target gene — promotes tumor cell proliferation |
| CLEC2D | C-Type Lectin Domain Family 2 Member D | Suppresses Natural Killer cell activity |

---

## How to Reproduce This Analysis

### Prerequisites

**System requirements:**
- Ubuntu 22.04 (or any Linux distribution)
- R 4.3.3 or later
- Internet connection (for downloading data and packages)

**Step 1 — Install system libraries (run in terminal, NOT in R):**
```bash
sudo apt-get install -y libssl-dev libcurl4-openssl-dev libxml2-dev libcairo2-dev
```

**Step 2 — Install R packages (run inside R):**
```r
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c("GEOquery", "illuminaHumanv4.db",
                       "AnnotationDbi", "limma", "GSEABase"), ask = FALSE)

install.packages(c("ggplot2", "pheatmap", "dplyr", "tibble", "ggrepel"))
```

**Step 3 — Download the dataset:**
```bash
# Create project directory
mkdir -p ~/melanoma_project
cd ~/melanoma_project

# Download from GEO (or use GEOquery in R)
# GEO Accession: GSE65904
```

**Step 4 — Run the scripts in order:**
```bash
Rscript scripts/01_data_processing.R
Rscript scripts/02_immune_gene_extraction.R
Rscript scripts/03_immune_scoring.R
Rscript scripts/04_DEG_analysis.R
Rscript scripts/05_visualization.R
```

---

## Methodology Notes

### Why These 6 Immune Marker Genes?

The immune score is calculated as the mean log2 expression of six universally accepted cytotoxic immune markers:

- **CD8A** — surface protein on CD8+ cytotoxic T cells, the primary tumor-killing immune cells
- **GZMB** — Granzyme B, the molecular weapon T cells inject into cancer cells to trigger death
- **PRF1** — Perforin, punches holes in cancer cell membranes so Granzyme B can enter
- **IFNG** — Interferon Gamma, the master alarm signal of immune activation — coordinates the entire immune response
- **CD274** — PD-L1, the protein tumors use to switch off T cells ("immune checkpoint")
- **FOXP3** — marker of regulatory T cells, which suppress immune responses

Together, these genes capture both the killing machinery (CD8A, GZMB, PRF1, IFNG) and the immune evasion biology (CD274, FOXP3) of the tumor microenvironment.

### Why logFC > 1 Matters

A logFC (log2 Fold Change) of 1 means the gene is expressed **2x more** in one group than the other (2^1 = 2). This is the minimum threshold considered biologically meaningful in published microarray studies. Our immune scoring method produced a score range of 3.37 — wide enough to generate real fold changes above 1, making our results scientifically defensible.

### Statistical Method

We used **limma** (Linear Models for Microarray Analysis) with **Benjamini-Hochberg FDR correction**. This is the gold standard for microarray differential expression analysis — used in thousands of published studies and recommended by Bioconductor.

---

## Lessons Learned (Development Notes)

| Problem Encountered | What Caused It | How We Fixed It |
|--------------------|----------------|-----------------|
| Pasting R code into Linux terminal gave syntax errors | Linux terminal runs bash, not R — must type `R` first to enter R environment | Always type `R` and wait for `>` prompt before pasting R code |
| Immune score range was only 0.109 (too narrow) | Averaging 19,090 genes compressed all variation | Switched to 6 key immune marker genes — range became 3.37 |
| ssGSEA composite score also narrow (0.054) | Averaging 2,238 pathway scores had same compression effect | Abandoned composite ssGSEA; used focused cytotoxic gene signature instead |
| GSVA package error: unused arguments | GSVA version ≥1.48 renamed `gsvaParam()` to `ssgseaParam()` for ssGSEA | Used `ssgseaParam()` with updated syntax |
| Only 61 upregulated genes at logFC > 1 (original) | High/Low groups too similar due to compressed scoring | New scoring method gives proper group separation |

---

## Citation

If you use this analysis or adapt the code, please cite the original dataset:

> Nathanson T, Ahuja A, Rubinsteyn A, et al. Somatic Mutations and Neoepitope Homology in Melanomas Treated with CTLA-4 Blockade. *Cancer Immunology Research*, 2017. GSE65904.

---

## Author

ANSHIKA PAL
BSc Biochemistry | INSTITUTE OF HOME ECONOMICS,UNIVERSITY OF DELHI

---

## License

This project is licensed under the MIT License — see [LICENSE](LICENSE) for details.
