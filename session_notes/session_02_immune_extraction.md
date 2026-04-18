# Session 2 — Immune Gene Extraction

**Dataset:** GSE65904 | **Date:** April 2026
**Environment:** Ubuntu 22.04 | R 4.3.3

---

## Objective

From our 21,187 annotated genes, extract the subset that are immune-related — genes that are known to be involved in immune system biology. This focuses our analysis on the part of the genome most relevant to immune activity in cancer.

---

## What is ImmuneSigDB?

ImmuneSigDB is a database maintained by the Broad Institute (a major genomics research centre at Harvard/MIT) as part of their MSigDB (Molecular Signatures Database). It contains over 4,000 gene sets — each a curated list of genes known to be active in specific immune processes, derived from hundreds of published immune experiments.

We use this database to define what counts as an "immune gene."

---

## Step-by-Step Results

### Step 1 — Download ImmuneSigDB GMT File

```bash
wget -O immune_sigdb.gmt \
  "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2023.2.Hs/c7.immunesigdb.v2023.2.Hs.symbols.gmt"
```

**What is a GMT file?** GMT (Gene Matrix Transposed) is a standard file format for storing gene sets. Each line is one gene set — first the name, then a description, then all the gene symbols.

| Property | Value |
|----------|-------|
| Source | Broad Institute MSigDB |
| Database | ImmuneSigDB (C7 collection) |
| File size | 6.4 MB |
| Status | Downloaded successfully |

---

### Step 2 — Extract Unique Immune Genes

```r
library(GSEABase)
gmt         <- getGmt("immune_sigdb.gmt")
immune_genes <- unique(unlist(geneIds(gmt)))
```

`geneIds()` extracts all gene symbols from all gene sets. `unique()` removes duplicates so each gene is counted once.

| Metric | Value |
|--------|-------|
| Total unique immune genes | 20,457 |
| File saved | immport_gene_list.csv |

---

### Step 3 — Match to Our Dataset

```r
matching_genes <- intersect(rownames(expr_log2), immune_genes)
immune_expr    <- expr_log2[matching_genes, ]
```

`intersect()` finds genes present in BOTH our dataset AND the immune gene database. We can only analyze genes we actually measured.

| Metric | Value |
|--------|-------|
| Total immune genes (database) | 20,457 |
| Total genes in our dataset | 21,187 |
| Matching immune genes | 19,090 |
| Match rate | **90% — excellent coverage** |
| Final matrix | 19,090 genes × 214 samples |
| File saved | immune_expr.csv |

---

## Errors Encountered and Fixes

| Error | Cause | Fix |
|-------|-------|-----|
| 404 Not Found (ImmPort GitHub URL) | ImmPort does not host a simple downloadable gene list | Used ImmuneSigDB from Broad Institute instead |
| Downloaded file was pathway names, not gene list | Wrong file downloaded | Used GMT file and extracted gene symbols with GSEABase |
| `could not find function "getGmt"` | library(GSEABase) not loaded | Always load library() before using any function |

---

## Output Files

| File | Description |
|------|-------------|
| immune_sigdb.gmt | ImmuneSigDB gene sets (Broad Institute, 4,872 sets) |
| immport_gene_list.csv | 20,457 unique immune gene symbols |
| immune_expr.csv | Immune expression matrix (19,090 × 214) |
