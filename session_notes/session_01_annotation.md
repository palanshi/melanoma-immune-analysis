# Session 1 — Data Download, Probe Annotation & log2 Transformation

**Dataset:** GSE65904 | **Platform:** GPL10558 | **Date:** April 2026
**Environment:** Ubuntu 22.04 | R 4.3.3

---

## Objective

Download the raw melanoma gene expression data from GEO (Gene Expression Omnibus — a public database that stores gene expression experiments from labs worldwide), convert the raw probe IDs into readable gene names, and normalize the data with a log2 transformation so it is ready for analysis.

---

## What is a Probe ID?

The Illumina HumanHT-12 microarray chip does not store gene names — it stores probe IDs (e.g., `ILMN_1343291`). Each probe is a short DNA sequence on the chip that physically binds to a matching RNA sequence from the sample. The chip has 47,323 such probes. We need to convert these IDs to gene symbols (like `CD8A`, `TP53`) using an annotation database.

---

## Step-by-Step Results

### Step 1 — System Library Installation (Ubuntu Terminal)

```bash
sudo apt-get install -y libssl-dev libcurl4-openssl-dev libxml2-dev libcairo2-dev
```

**Why:** R packages that handle internet connections and graphics need these underlying system tools installed first. Skipping this causes errors when installing Bioconductor packages.

**Result:** SUCCESS

---

### Step 2 — R Package Installation

```r
BiocManager::install(c("GEOquery", "AnnotationDbi", "illuminaHumanv4.db"))
install.packages("dplyr")
```

**Key package:** `illuminaHumanv4.db` — the annotation database specifically for the Illumina HumanHT-12 V4 chip used in GSE65904. Using the wrong chip's database (e.g., Affymetrix hgu133plus2.db) would produce incorrect or empty mappings.

**Result:** All packages installed successfully

---

### Step 3 — Loading the Expression Data

```r
expr <- read.delim("expression_clean.txt", row.names=1, check.names=FALSE)
```

| Parameter | Value |
|-----------|-------|
| File | expression_clean.txt |
| Probes (rows) | 47,323 |
| Samples (columns) | 214 |
| Probe ID format | ILMN_XXXXXXX (Illumina confirmed) |

---

### Step 4 — Probe ID to Gene Symbol Mapping

```r
gene_symbols <- mapIds(illuminaHumanv4.db,
                       keys     = rownames(expr),
                       column   = "SYMBOL",
                       keytype  = "PROBEID",
                       multiVals = "first")
```

**What `mapIds()` does:** Looks up each probe ID in the annotation database and returns the gene symbol it maps to. `multiVals = "first"` means if a probe maps to multiple genes, take the first one.

| Metric | Value |
|--------|-------|
| Total probes | 47,323 |
| Successfully mapped | 35,689 (75%) |
| Failed to map (NA) | 11,634 |
| Mapping rate | 75% — acceptable for this platform |

---

### Step 5 — Collapsing Duplicate Probes

Multiple probes can map to the same gene. We collapse them by taking the mean expression across all probes for the same gene.

```r
expr_final <- expr_df %>%
  group_by(GeneSymbol) %>%
  summarise(across(everything(), mean, na.rm=TRUE)) %>%
  tibble::column_to_rownames("GeneSymbol")
```

**Why mean and not max?** Taking the mean across multiple probes is more statistically valid — it reduces noise from any single noisy probe rather than amplifying it.

| Metric | Value |
|--------|-------|
| Final unique genes | 21,187 |
| Samples | 214 |
| File saved | GSE65904_annotated.csv |

---

### Step 6 — log2 Transformation

```r
expr_log2 <- log2(expr_final + 1)
```

**Why log2?** Raw microarray values range from 89 to 26,508 — a 300-fold range. This makes statistical analysis and visualization unreliable. Log2 transformation compresses this into a 6.5 to 14.7 range where differences are interpretable.

**Why +1?** Because log2(0) = negative infinity which breaks all downstream analysis. Adding 1 before transforming ensures the minimum possible value is log2(1) = 0.

| Metric | Before (Raw) | After log2(x+1) |
|--------|-------------|-----------------|
| Minimum | 89.55 | 6.50 |
| Maximum | 26,508.71 | 14.69 |
| Mean | 544.37 | 7.95 |

**File saved:** GSE65904_log2_annotated.csv

---

## Key Rules Learned

1. **Always install system libraries BEFORE R packages** — missing system libraries cause cryptic errors
2. **Type `R` and press Enter before pasting any R code** — pasting R code into Linux terminal causes syntax errors because bash (Linux language) and R are different languages
3. **Use chip-specific annotation database** — GSE65904 uses Illumina chip so `illuminaHumanv4.db` is required, not Affymetrix databases
4. **Always add +1 before log2 transformation** — prevents log2(0) = -Infinity errors
5. **Collapse duplicate probes using mean** — more statistically valid than taking first occurrence

---

## Output Files

| File | Description |
|------|-------------|
| GSE65904_annotated.csv | 21,187 gene symbols × 214 samples (raw values) |
| GSE65904_log2_annotated.csv | Same matrix after log2(x+1) transformation |
