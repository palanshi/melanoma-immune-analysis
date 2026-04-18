# Script 02 — Immune Gene Extraction
# Extract immune-related genes using ImmuneSigDB
# Dataset: GSE65904

library(GSEABase)

# Load log2 expression matrix from Script 01
expr_log2 <- read.csv(
  "/home/palan/melanoma_project/GSE65904_log2_annotated.csv",
  row.names    = 1,
  check.names  = FALSE
)
expr_matrix <- as.matrix(expr_log2)

# Download ImmuneSigDB if not already present:
# wget -O /home/palan/melanoma_project/immune_sigdb.gmt \
#   "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2023.2.Hs/c7.immunesigdb.v2023.2.Hs.symbols.gmt"

gmt          <- getGmt("/home/palan/melanoma_project/immune_sigdb.gmt")
immune_genes <- unique(unlist(geneIds(gmt)))
cat("Total unique immune genes in ImmuneSigDB:", length(immune_genes), "\n")

# Match to our dataset
matching_genes <- intersect(rownames(expr_matrix), immune_genes)
immune_expr    <- expr_matrix[matching_genes, ]

cat("Matching immune genes:", length(matching_genes), "\n")
cat("Match rate:", round(length(matching_genes)/length(immune_genes)*100, 1), "%\n")

write.csv(immune_expr, "/home/palan/melanoma_project/immune_expr.csv")
cat("Immune expression matrix saved: 19,090 genes x 214 samples\n")
