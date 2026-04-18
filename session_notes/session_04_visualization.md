# Session 4 — Visualization: Volcano Plot & Heatmap

**Dataset:** GSE65904 | **Date:** April 2026
**Environment:** Ubuntu 22.04 | R 4.3.3

---

## Objective

Create publication-quality visualizations of the DEG results — a volcano plot showing the statistical landscape of all 21,187 genes, and a heatmap showing the expression pattern of the top DEGs across all 214 samples.

---

## Plot 1 — Volcano Plot

### What is a volcano plot?

A volcano plot is the standard visualization for differential expression results. Every dot is one gene.

- **X axis = logFC** (how different the gene is between High and Low groups)
  - Right side = upregulated in High immune group
  - Left side = downregulated in High immune group (= upregulated in Low immune group)
- **Y axis = -log10(adjusted p-value)** (how statistically confident we are)
  - Higher = more significant
  - We use -log10 because p-values like 0.00001 are hard to plot — -log10(0.00001) = 5, which is readable

The plot looks like a volcano because significant genes (high Y) and large fold changes (far left or right on X) form two "arms" rising up from the mass of grey dots in the middle.

### Threshold lines
- **Vertical dashed lines at logFC = ±1** — minimum biologically meaningful fold change
- **Horizontal dashed line at -log10(0.05)** — FDR significance threshold

### Code

```r
library(ggplot2)
library(ggrepel)

deg_results$Status <- "Not Significant"
deg_results$Status[deg_results$adj.P.Val < 0.05 & deg_results$logFC >  1] <- "Upregulated"
deg_results$Status[deg_results$adj.P.Val < 0.05 & deg_results$logFC < -1] <- "Downregulated"

ggplot(deg_results, aes(x=logFC, y=-log10(adj.P.Val), color=Status)) +
  geom_point(alpha=0.55, size=1.2) +
  geom_text_repel(...) +   # non-overlapping gene name labels
  geom_vline(xintercept=c(-1,1), linetype="dashed") +
  geom_hline(yintercept=-log10(0.05), linetype="dashed") +
  scale_color_manual(values=c(
    "Upregulated"     = "#E53935",  # red
    "Downregulated"   = "#1E88E5",  # blue
    "Not Significant" = "#BDBDBD"   # grey
  ))
```

**File saved:** FINAL_volcano_plot.png (1400 × 1000 px)

---

## Plot 2 — Heatmap

### What is a heatmap?

A heatmap shows the expression level of many genes (rows) across many samples (columns) as a colour grid. Red = high expression, Blue = low expression.

We show the top 30 upregulated + top 30 downregulated genes (60 total) across all 214 samples. If the analysis worked correctly, you will see a clear pattern:
- The left block (High immune group) will be red for upregulated genes and blue for downregulated genes
- The right block (Low immune group) will show the opposite pattern

### Key parameters

```r
pheatmap(
  heat_data,
  scale        = "row",    # normalise each gene independently
  cluster_rows = TRUE,     # group similar genes together
  cluster_cols = FALSE,    # keep samples in our defined High/Low order
  show_colnames = FALSE    # 214 sample names would be unreadable
)
```

**What `scale = "row"` does:** For each gene, subtracts the mean expression and divides by the standard deviation. This makes all genes comparable on the same colour scale regardless of their absolute expression level. Without this, a highly expressed gene would dominate the colour scale and wash out differences in low-expressed genes.

**Annotation bar:** A coloured bar above the heatmap columns showing which group each sample belongs to (blue = High immune, orange = Low immune). This lets you visually confirm the pattern aligns with the grouping.

**File saved:** FINAL_heatmap.png (1600 × 1400 px)

---

## How to View Plots on Ubuntu

```bash
# View any PNG file with Ubuntu's built-in image viewer
eog /home/palan/melanoma_project/FINAL_volcano_plot.png
eog /home/palan/melanoma_project/FINAL_heatmap.png
```

---

## Common Errors in This Session

| Error | Cause | Fix |
|-------|-------|-----|
| `null device 1` after `dev.off()` | Not an error — just means the file was saved and closed successfully | Ignore — your PNG is saved |
| `could not find function "geom_text_repel"` | ggrepel library not loaded | Add `library(ggrepel)` before plotting |
| Plot saved but blank | Forgot to put plot code between `png()` and `dev.off()` | Always wrap plot code: `png() → plot → dev.off()` |

---

## Output Files

| File | Description |
|------|-------------|
| FINAL_volcano_plot.png | Volcano plot — all 21,187 genes coloured by significance |
| FINAL_heatmap.png | Heatmap — top 60 DEGs across 214 samples |
