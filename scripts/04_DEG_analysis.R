# Script 04 — Differential Gene Expression Analysis
# Method: limma with Benjamini-Hochberg FDR correction
# Comparison: High vs Low immune group
# Dataset: GSE65904

library(limma)
library(dplyr)

# Load expression matrix and group assignments
expr_log2 <- read.csv(
  "/home/palan/melanoma_project/GSE65904_log2_annotated.csv",
  row.names   = 1,
  check.names = FALSE
)
expr_matrix <- as.matrix(expr_log2)

score_df <- read.csv("/home/palan/melanoma_project/final_immune_groups.csv")

# Match samples
common_samples <- intersect(colnames(expr_matrix), score_df$SampleID)
expr_subset    <- expr_matrix[, common_samples]
group_vector   <- score_df$Group[match(common_samples, score_df$SampleID)]

cat("Samples matched for DEG:", length(common_samples), "\n")
cat("High:", sum(group_vector == "High"), "| Low:", sum(group_vector == "Low"), "\n")

# Build design matrix and run limma
group_factor <- factor(group_vector, levels = c("Low", "High"))
design       <- model.matrix(~ 0 + group_factor)
colnames(design) <- c("Low", "High")

fit      <- lmFit(expr_subset, design)
contrast <- makeContrasts(High - Low, levels = design)
fit2     <- contrasts.fit(fit, contrast)
fit2     <- eBayes(fit2)

deg_results <- topTable(fit2, coef=1, number=Inf,
                        adjust.method="BH", sort.by="P")
deg_results$Gene   <- rownames(deg_results)
deg_results$Status <- "Not Significant"
deg_results$Status[deg_results$adj.P.Val < 0.05 & deg_results$logFC >  1] <- "Upregulated"
deg_results$Status[deg_results$adj.P.Val < 0.05 & deg_results$logFC < -1] <- "Downregulated"

cat("\n==========================================\n")
cat("         FINAL DEG RESULTS\n")
cat("==========================================\n")
cat("Total genes tested:                 ", nrow(deg_results), "\n")
cat("Significant (FDR < 0.05):           ", sum(deg_results$adj.P.Val < 0.05), "\n")
cat("Upregulated in High  (logFC > 1):   ", sum(deg_results$Status == "Upregulated"), "\n")
cat("Downregulated in High (logFC < -1): ", sum(deg_results$Status == "Downregulated"), "\n")
cat("==========================================\n")

# Save results
write.csv(deg_results,
          "/home/palan/melanoma_project/FINAL_DEG_results.csv",
          row.names = TRUE)

sig_degs <- deg_results[deg_results$adj.P.Val < 0.05 & abs(deg_results$logFC) > 1, ]
write.csv(sig_degs,
          "/home/palan/melanoma_project/significant_DEGs.csv",
          row.names = TRUE)

cat("Results saved.\n")
