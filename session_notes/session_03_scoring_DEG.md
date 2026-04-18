# Session 3 — Immune Scoring, Group Division & DEG Analysis

**Dataset:** GSE65904 | **Date:** April 2026
**Environment:** Ubuntu 22.04 | R 4.3.3

---

## Objective

Score each of the 214 tumor samples by their immune activity level, divide them into High and Low immune groups, and find which genes are significantly different between the two groups.

---

## Scoring Approach: Evolution and Reasoning

This session involved solving a key methodological problem. Three approaches were tried before arriving at the correct one.

---

### Approach 1 — Mean of 19,090 Immune Genes (FAILED — Too Narrow)

```r
immune_score <- colMeans(immune_expr, na.rm = TRUE)
```

**What happened:**

| Metric | Value |
|--------|-------|
| Score range | 7.97 – 8.08 |
| Range width | **0.109** — extremely narrow |
| DEGs at logFC > 1 | Only 61 upregulated, 0 downregulated |

**Why it failed:** Averaging 19,090 numbers per sample is like asking 19,090 people their opinions and taking the average — every sample ends up near the same middle value. The law of large numbers collapses all variation. With groups barely separated, logFC between High and Low was tiny.

---

### Approach 2 — ssGSEA with ImmuneSigDB (FAILED — Same Problem)

ssGSEA (Single Sample Gene Set Enrichment Analysis) was used to score each sample across 2,238 filtered immune pathways, then averaged those pathway scores.

```r
ssgsea_params <- ssgseaParam(exprData = expr_matrix, geneSets = final_gene_sets)
ssgsea_scores <- gsva(ssgsea_params, verbose = TRUE)
composite     <- colMeans(ssgsea_scores)
```

**What happened:**

| Metric | Value |
|--------|-------|
| Individual pathway score range | -0.295 to 0.705 (wide — good signal exists) |
| Composite score range | **0.244 – 0.297 (range: 0.054)** — still narrow |

**Why it failed:** The same averaging problem, one level up. Averaging 2,238 pathway scores still compresses variation. Additionally, ImmuneSigDB pathway names are experiment-specific (e.g., `GSE25123_CTRL_VS_ROSIGLITAZONE_STIM_PPARG_KO_MACROPHAGE_UP`) — not clean biological names suitable for a published methods section.

**Technical note:** GSVA version ≥1.48 requires `ssgseaParam()` instead of `gsvaParam(..., method="ssgsea")`. The API changed between versions.

---

### Approach 3 — 6-Gene Cytotoxic Immune Signature (SUCCESS ✅)

Instead of averaging thousands of genes or pathways, we used the mean expression of exactly **6 universally accepted immune marker genes** that are known to capture anti-tumor immune activity in melanoma.

```r
immune_markers <- c("CD8A", "GZMB", "PRF1", "IFNG", "CD274", "FOXP3")
marker_expr    <- expr_matrix[immune_markers, ]
immune_score   <- colMeans(marker_expr, na.rm = TRUE)
```

**Why these 6 genes:**

| Gene | Full Name | Biological Role |
|------|-----------|-----------------|
| CD8A | CD8a Molecule | Surface marker of cytotoxic T cells — the primary tumor-killing immune cells |
| GZMB | Granzyme B | Enzyme injected by T cells into cancer cells to trigger programmed death |
| PRF1 | Perforin 1 | Punches holes in cancer cell membranes so Granzyme B can enter |
| IFNG | Interferon Gamma | Master alarm signal of immune activation — coordinates the entire anti-tumor response |
| CD274 | PD-L1 | Protein on tumor surface that switches off T cells ("immune checkpoint") |
| FOXP3 | Forkhead Box P3 | Master regulator of suppressive regulatory T cells |

**What happened:**

| Metric | Value |
|--------|-------|
| Minimum score | 6.8039 |
| Maximum score | 10.1724 |
| Range | **3.3685** — biologically meaningful |
| Median cutoff | 7.7798 |
| High immune group | 107 samples |
| Low immune group | 107 samples |

A range of 3.37 on the log2 scale means High immune tumors have approximately **10x more cytotoxic immune activity** than Low immune tumors (2^3.37 ≈ 10.3).

---

## DEG Analysis with limma

```r
group_factor <- factor(group_vector, levels = c("Low", "High"))
design       <- model.matrix(~ 0 + group_factor)
colnames(design) <- c("Low", "High")

fit      <- lmFit(expr_subset, design)
contrast <- makeContrasts(High - Low, levels = design)
fit2     <- contrasts.fit(fit, contrast)
fit2     <- eBayes(fit2)

deg_results <- topTable(fit2, coef=1, number=Inf,
                        adjust.method="BH", sort.by="P")
```

**Key concepts:**

- **Design matrix:** A table of 0s and 1s telling limma which sample belongs to which group
- **Contrast:** Explicitly defines the comparison direction (High minus Low)
- **eBayes:** Empirical Bayes moderation — borrows information across all genes to stabilize estimates, especially useful with small group sizes
- **BH correction:** Benjamini-Hochberg FDR controls the proportion of false positives when testing 21,187 genes simultaneously

---

## Key Rules Learned

1. **Averaging too many values always compresses variation** — the more things you average, the more samples look the same
2. **Focused biological signatures outperform mega-averages** — 6 meaningful genes > 19,090 random immune genes for grouping purposes
3. **Score range must be wide for logFC to be meaningful** — narrow range = tiny fold changes = unpublishable results
4. **GSVA API changes between versions** — always check package version before using function names from tutorials
5. **Always paste R code inside R** — the `>` prompt confirms you are in R; `$` means you are in Linux bash

---

## Output Files

| File | Description |
|------|-------------|
| final_immune_groups.csv | 214 samples with immune score and High/Low group label |
| FINAL_DEG_results.csv | Full DEG table for all 21,187 genes |
| significant_DEGs.csv | Significant DEGs only (FDR < 0.05, \|logFC\| > 1) |
