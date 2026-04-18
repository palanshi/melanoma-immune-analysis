# Script 01 — Data Processing
# Probe ID annotation and log2 transformation
# Dataset: GSE65904 | Platform: GPL10558

# -------------------------------------------------------
# Load libraries
# -------------------------------------------------------
library(AnnotationDbi)
library(illuminaHumanv4.db)
library(dplyr)
library(tibble)

# -------------------------------------------------------
# Load raw expression data
# -------------------------------------------------------
expr <- read.delim(
  "/home/palan/melanoma_project/expression_clean.txt",
  row.names    = 1,
  check.names  = FALSE
)
cat("Raw data loaded:", nrow(expr), "probes x", ncol(expr), "samples\n")

# -------------------------------------------------------
# Map probe IDs to gene symbols
# -------------------------------------------------------
gene_symbols <- mapIds(
  illuminaHumanv4.db,
  keys      = rownames(expr),
  column    = "SYMBOL",
  keytype   = "PROBEID",
  multiVals = "first"
)

cat("Probes mapped:", sum(!is.na(gene_symbols)), "\n")
cat("Probes unmapped (NA):", sum(is.na(gene_symbols)), "\n")

# -------------------------------------------------------
# Remove unmapped probes and collapse duplicates by mean
# -------------------------------------------------------
expr_df         <- expr
expr_df$GeneSymbol <- gene_symbols
expr_df         <- expr_df[!is.na(expr_df$GeneSymbol), ]

expr_final <- expr_df %>%
  group_by(GeneSymbol) %>%
  summarise(across(everything(), mean, na.rm = TRUE)) %>%
  tibble::column_to_rownames("GeneSymbol")

cat("Final genes after collapsing:", nrow(expr_final), "\n")

write.csv(expr_final, "/home/palan/melanoma_project/GSE65904_annotated.csv")

# -------------------------------------------------------
# log2(x+1) transformation
# -------------------------------------------------------
expr_log2 <- log2(expr_final + 1)

cat("log2 range:", round(min(expr_log2), 2), "to", round(max(expr_log2), 2), "\n")

write.csv(expr_log2, "/home/palan/melanoma_project/GSE65904_log2_annotated.csv")
cat("log2 matrix saved.\n")
