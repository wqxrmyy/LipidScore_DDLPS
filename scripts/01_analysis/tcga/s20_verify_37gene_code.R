# S20: Verify the 37-gene PCA code provided by the user, whether it reproduces B or C
sink(file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work", "s20_verify_out.txt"))

setwd(file.path(Sys.getenv("LPS_DATA_ROOT", "."), "1"))

lipid_genes_37 <- c(
  "ACSL1", "ACSL3", "ACSL4", "ACSL5", "ACACA", "ACACB", "ACADM",
  "ACADS", "ACADVL", "ACLY", "ACOX1", "ACSS2", "ALDH1B1", "ALDH2",
  "ALDH3A2", "ALDH9A1", "ANGPTL4", "APOA1", "APOA2", "APOA4",
  "APOB", "APOC1", "APOC2", "APOC3", "APOC4", "APOE", "CETP",
  "CPT1A", "CPT2", "FABP1", "FABP2", "FABP3", "FABP4", "FABP5",
  "FABP6", "FABP7", "FASN"
)
cat("37 gene list length:", length(lipid_genes_37), "\n")

log2cpm <- readRDS("data/raw/TCGA_LPS_real_log2cpm.rds")
cat("log2cpm dim:", dim(log2cpm), "\n")

suppressMessages({
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

ensembl_ids <- gsub("\\.[0-9]+$", "", rownames(log2cpm))
gene_symbols <- mapIds(org.Hs.eg.db, keys = ensembl_ids,
                       column = "SYMBOL", keytype = "ENSEMBL",
                       multiVals = "first")

keep <- !is.na(gene_symbols)
log2cpm_filtered <- log2cpm[keep, ]
rownames(log2cpm_filtered) <- gene_symbols[keep]

log2cpm_clean <- aggregate(log2cpm_filtered,
                           by = list(rownames(log2cpm_filtered)),
                           FUN = mean)
rownames(log2cpm_clean) <- log2cpm_clean$Group.1
log2cpm_clean$Group.1 <- NULL
log2cpm_clean <- as.matrix(log2cpm_clean)

available_genes <- lipid_genes_37[lipid_genes_37 %in% rownames(log2cpm_clean)]
cat("Actual number of genes available:", length(available_genes), "/ 37\n")
cat("Missing genes:", setdiff(lipid_genes_37, rownames(log2cpm_clean)), "\n")

expr_matrix <- t(log2cpm_clean[available_genes, ])
cat("expr_matrix dim (sample x gene):", dim(expr_matrix), "\n")

pca_result <- prcomp(expr_matrix, scale. = TRUE, center = TRUE)
cat("PC1 variance proportion:", round(summary(pca_result)$importance[2,1], 4), "\n")
lipid_score_new <- pca_result$x[, 1]

# Compare to B score (37genes csv)
b_file <- "data/results/02_feature_scores_37genes.csv"
b <- read.csv(b_file)
cat("\n=== File B (02_feature_scores_37genes.csv) ===\n")
cat("Number of B rows:", nrow(b), "| B column name:", paste(colnames(b), collapse=", "), "\n")
cat("B range:", range(b[[2]], na.rm=TRUE), "\n")
cat("B first 3 lines sample:", head(b[[1]], 3), "\n")

# Align sample names
# The new score rownames are TCGA samples (may include .01A, etc.); the sample column of B needs to be checked
cat("\ntop 3 rownames of the new score:", head(rownames(expr_matrix), 3), "\n")
cat("B's sample top 3:", head(b[[1]], 3), "\n")

# Try matching: by rownames or sample
new_score_vec <- setNames(lipid_score_new, rownames(expr_matrix))
b_vec <- setNames(b[[2]], b[[1]])

common <- intersect(names(new_score_vec), names(b_vec))
cat("\nsamples with exact name match:", length(common), "\n")
if (length(common) == 0) {
  # Try truncating to 12-bit TCGA barcode
  short_new <- substr(names(new_score_vec), 1, 12)
  short_b <- substr(names(b_vec), 1, 12)
  common <- intersect(short_new, short_b)
  cat("Truncate the number of matching samples to 12 bits:", length(common), "\n")
  if (length(common) > 0) {
    m_new <- new_score_vec[match(common, short_new)]
    m_b <- b_vec[match(common, short_b)]
  }
} else {
  m_new <- new_score_vec[common]
  m_b <- b_vec[common]
}

if (length(common) > 1) {
  r <- cor(m_new, m_b, method="pearson")
  cat("New score vs Pearson r of B:", round(r, 6), "\n")
  # linear regression
  fit <- lm(m_b ~ m_new)
  cat("B = ", round(coef(fit)[2],6), " * new + ", round(coef(fit)[1],6), "\n")
  cat("R^2:", round(summary(fit)$r.squared, 6), "\n")
  cat("residual max abs:", round(max(abs(resid(fit))), 6), "\n")
}

# Compare to C score
c_file <- "data/results/02_feature_scores.csv"
c_rows <- read.csv(c_file, check.names=FALSE)
cat("\n=== File C (02_feature_scores.csv) ===\n")
cat("C number of rows:", nrow(c_rows), "| C column name:", paste(colnames(c_rows), collapse=", "), "\n")
c_vec <- setNames(c_rows[["Lipid_Metabolism_Score"]], c_rows[[1]])
cat("C range:", range(c_vec, na.rm=TRUE), "\n")

# The new score is only on the TCGA 50 sample; these are also the TCGA samples in C
common_c <- intersect(names(new_score_vec), names(c_vec))
cat("New score vs exact name match for C:", length(common_c), "\n")
if (length(common_c) == 0) {
  short_new <- substr(names(new_score_vec), 1, 12)
  short_c <- substr(names(c_vec), 1, 12)
  common_c <- intersect(short_new, short_c)
  cat("Truncate 12-bit matches:", length(common_c), "\n")
  if (length(common_c) > 0) {
    m_new2 <- new_score_vec[match(common_c, short_new)]
    m_c <- c_vec[match(common_c, short_c)]
  }
} else {
  m_new2 <- new_score_vec[common_c]
  m_c <- c_vec[common_c]
}
if (length(common_c) > 1) {
  r2 <- cor(m_new2, m_c, method="pearson")
  cat("New score vs Pearson r for C:", round(r2, 6), "\n")
  fit2 <- lm(m_c ~ m_new2)
  cat("C = ", round(coef(fit2)[2],6), " * new + ", round(coef(fit2)[1],6), "\n")
  cat("R^2:", round(summary(fit2)$r.squared, 6), "\n")
  cat("residual max abs:", round(max(abs(resid(fit2))), 6), "\n")
}

sink()
cat("DONE\n")
