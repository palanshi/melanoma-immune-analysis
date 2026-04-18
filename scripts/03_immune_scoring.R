# Script 03 — Immune Scoring & Group Division
# Uses 6-gene cytotoxic immune signature
# Dataset: GSE65904

# Load expression matrix
expr_log2 <- read.csv(
  "/home/palan/melanoma_project/GSE65904_log2_annotated.csv",
  row.names   = 1,
  check.names = FALSE
)
expr_matrix <- as.matrix(expr_log2)

# -------------------------------------------------------
# 6-Gene Cytotoxic Immune Signature Score
# These genes represent the core tumor-killing immune machinery
# Used in published melanoma immunotherapy papers
# -------------------------------------------------------
immune_markers     <- c("CD8A", "GZMB", "PRF1", "IFNG", "CD274", "FOXP3")
available_markers  <- immune_markers[immune_markers %in% rownames(expr_matrix)]

cat("Immune marker genes found:", paste(available_markers, collapse=", "), "\n")

marker_expr  <- expr_matrix[available_markers, ]
immune_score <- colMeans(marker_expr, na.rm = TRUE)

cat("\n--- IMMUNE SCORE SUMMARY ---\n")
cat("Min:", round(min(immune_score), 4), "\n")
cat("Max:", round(max(immune_score), 4), "\n")
cat("Range:", round(max(immune_score) - min(immune_score), 4), "\n")

# Median split into High and Low groups
median_val  <- median(immune_score)
score_df    <- data.frame(
  SampleID    = names(immune_score),
  ImmuneScore = immune_score,
  Group       = ifelse(immune_score >= median_val, "High", "Low")
)

cat("Median cutoff:", round(median_val, 4), "\n")
cat("High immune group:", sum(score_df$Group == "High"), "samples\n")
cat("Low immune group: ", sum(score_df$Group == "Low"),  "samples\n")

write.csv(score_df,
          "/home/palan/melanoma_project/final_immune_groups.csv",
          row.names = FALSE)
cat("Group assignments saved.\n")
