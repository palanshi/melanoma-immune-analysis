# Script 05 — Visualization: Volcano Plot & Heatmap
# Dataset: GSE65904

library(ggplot2)
library(ggrepel)
library(pheatmap)

# Load DEG results and expression data
deg_results <- read.csv(
  "/home/palan/melanoma_project/FINAL_DEG_results.csv",
  row.names   = 1
)
expr_log2 <- read.csv(
  "/home/palan/melanoma_project/GSE65904_log2_annotated.csv",
  row.names   = 1,
  check.names = FALSE
)
score_df <- read.csv("/home/palan/melanoma_project/final_immune_groups.csv")

expr_matrix    <- as.matrix(expr_log2)
common_samples <- intersect(colnames(expr_matrix), score_df$SampleID)
expr_subset    <- expr_matrix[, common_samples]
group_vector   <- score_df$Group[match(common_samples, score_df$SampleID)]

# -------------------------------------------------------
# VOLCANO PLOT
# -------------------------------------------------------
label_genes <- c(
  rownames(head(deg_results[deg_results$Status == "Upregulated",   ], 12)),
  rownames(head(deg_results[deg_results$Status == "Downregulated", ], 12))
)
deg_results$Label <- ifelse(rownames(deg_results) %in% label_genes,
                             rownames(deg_results), "")

png("/home/palan/melanoma_project/FINAL_volcano_plot.png",
    width = 1400, height = 1000, res = 130)

ggplot(deg_results, aes(x=logFC, y=-log10(adj.P.Val),
                         color=Status, label=Label)) +
  geom_point(alpha=0.55, size=1.2) +
  geom_text_repel(data=subset(deg_results, Label != ""),
                  size=3.2, fontface="bold",
                  box.padding=0.45, max.overlaps=25) +
  geom_vline(xintercept=c(-1,1), linetype="dashed",
             color="grey40", linewidth=0.7) +
  geom_hline(yintercept=-log10(0.05), linetype="dashed",
             color="grey40", linewidth=0.7) +
  scale_color_manual(values=c("Upregulated"="#E53935",
                               "Downregulated"="#1E88E5",
                               "Not Significant"="#BDBDBD")) +
  labs(title   = "Volcano Plot — High vs Low Immune Group (GSE65904, n=214)",
       subtitle = paste0("Upregulated: ", sum(deg_results$Status=="Upregulated"),
                         "  |  Downregulated: ", sum(deg_results$Status=="Downregulated"),
                         "  |  FDR < 0.05, |logFC| > 1"),
       x = "log2 Fold Change (High vs Low)",
       y = "-log10 Adjusted P-value (FDR)",
       caption = "Scoring: mean of CD8A, GZMB, PRF1, IFNG, CD274, FOXP3") +
  theme_classic(base_size=13) +
  theme(plot.title=element_text(face="bold"), legend.position="top")

dev.off()
cat("Volcano plot saved.\n")

# -------------------------------------------------------
# HEATMAP
# -------------------------------------------------------
n          <- 30
up_genes   <- rownames(head(deg_results[deg_results$Status=="Upregulated",  ], n))
down_genes <- rownames(head(deg_results[deg_results$Status=="Downregulated",], n))
hmap_genes <- c(up_genes, down_genes)
hmap_genes <- hmap_genes[hmap_genes %in% rownames(expr_subset)]

heat_data    <- expr_subset[hmap_genes, ]
sample_order <- c(common_samples[group_vector=="High"],
                  common_samples[group_vector=="Low"])
heat_data    <- heat_data[, sample_order]

ann_col    <- data.frame(
  ImmuneGroup = group_vector[match(sample_order, common_samples)],
  row.names   = sample_order
)
ann_colors <- list(ImmuneGroup = c(High="#2196F3", Low="#FF5722"))

png("/home/palan/melanoma_project/FINAL_heatmap.png",
    width=1600, height=1400, res=130)

pheatmap(heat_data,
         annotation_col    = ann_col,
         annotation_colors = ann_colors,
         scale             = "row",
         cluster_rows      = TRUE,
         cluster_cols      = FALSE,
         show_colnames     = FALSE,
         show_rownames     = TRUE,
         fontsize_row      = 7.5,
         color = colorRampPalette(c("#1565C0","white","#B71C1C"))(100),
         main  = "Top 30 Up + 30 Down DEGs — GSE65904\nFDR < 0.05, |logFC| > 1")

dev.off()
cat("Heatmap saved.\n")
cat("\n=== ALL VISUALIZATIONS COMPLETE ===\n")
cat("eog /home/palan/melanoma_project/FINAL_volcano_plot.png\n")
cat("eog /home/palan/melanoma_project/FINAL_heatmap.png\n")
