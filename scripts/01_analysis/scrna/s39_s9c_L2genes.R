# ============================================================
# Step 9c · L2 layer gene expression (interpretation basis for panel C/D + key verification)
# Purpose: See clearly what "high-scoring categories" and "categories annotated as Adipo diff" express
# Extract 6 scoring genes + 3 fat identity anchor genes (Step 2 has been determined: FABP4 / CD36 / PPARG)
# ⚠️ This script only describes, without any filtering/choosing; the output is for manual interpretation
# ============================================================
suppressWarnings(suppressMessages({library(Seurat); library(Matrix)}))
W <- file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work")
OUTD <- file.path(W, "p5_figures", "fig5_data")
GENES <- c("SREBF1", "SCD", "HMGCR", "ACLY", "PPARG", "FASN",   # score 6-gene set
           "FABP4", "CD36", "ADIPOQ", "PLIN1", "LPL", "CEBPA",  # Fat identity/differentiation
           "COL1A1", "MDM2", "CDK4", "PTPRC", "PECAM1", "ACTA2")# pedigree disproof
REP <- character(); A <- function(...) { l <- paste(...); cat(l, "\n"); REP <<- c(REP, l) }

A("=== Step 9c · L2 layer gene expression ===")
obj <- readRDS(file.path(W, "s39_seurat.s6.rds"))
md  <- obj@meta.data
stopifnot("L2" %in% colnames(md))
grp <- as.character(md$L2)
miss <- setdiff(GENES, rownames(obj)); A("Missing genes:", if (length(miss)) paste(miss, collapse=",") else "none")

mat <- as(GetAssayData(obj, assay = "RNA", layer = "data")[GENES, , drop = FALSE], "dgCMatrix")
A("matrix:", nrow(mat), "×", ncol(mat))

rows <- list()
for (g in GENES) for (cl in sort(unique(grp))) {
  x <- mat[g, grp == cl]
  rows[[length(rows) + 1]] <- data.frame(
    gene = g, L2 = cl, n_cells = length(x),
    pct_exp = 100 * mean(x > 0), mean_exp = mean(expm1(x)),
    stringsAsFactors = FALSE)
}
df <- do.call(rbind, rows)
write.csv(df, file.path(OUTD, "L2_genes.csv"), row.names = FALSE, fileEncoding = "utf-8")

# ---- Interpretation Table 1: Average z (cross-category normalization) of each L2 category on "6-score genes" ----------
pv <- tapply(df$mean_exp[df$gene %in% GENES[1:6]],
             list(df$L2[df$gene %in% GENES[1:6]], df$gene[df$gene %in% GENES[1:6]]),
             identity)
pv <- pv[, GENES[1:6]]
z  <- scale(pv)
A("")
A("--- 6 Scored genes within each class of L2 z (cross-class normalization) ---")
ord <- order(-rowMeans(z[, c("SCD", "FASN", "PPARG"), drop = FALSE]))
print(round(z[ord, ], 2))

# ---- Interpretation Table 2: Fat identity anchor gene (pct_exp%) ----------------------------------
pct <- tapply(df$pct_exp, list(df$L2, df$gene), identity)
A("")
A("--- Fat identity anchor gene pct_exp(%) ---")
print(round(pct[ord, c("FABP4", "CD36", "PPARG", "ADIPOQ", "PLIN1", "LPL", "SCD", "FASN")], 1))

# ----Interpretation Table 3: Pedigree disproving genes (pct_exp%)---------------------------------
A("")
A("--- Pedigree disproven gene pct_exp(%) ---")
print(round(pct[ord, c("PTPRC", "PECAM1", "ACTA2", "COL1A1", "MDM2", "CDK4")], 1))

# ----Key comparison: Adipo diff vs Normal adipocytes ------------------------------
A("")
A("--- ★ Adipo diff vs Normal adipocytes (mean_exp / pct_exp) ---")
sub <- df[df$L2 %in% c("Adipo diff", "Normal adipocytes"), ]
for (g in GENES) {
  a <- sub[sub$gene == g & sub$L2 == "Adipo diff", ]
  b <- sub[sub$gene == g & sub$L2 == "Normal adipocytes", ]
  if (nrow(a) && nrow(b))
    A(sprintf("  %-8s Adipo diff %6.3f (%5.1f%%) | Normal adipocytes %6.3f (%5.1f%%)",
              g, a$mean_exp, a$pct_exp, b$mean_exp, b$pct_exp))
}
writeLines(REP, file.path(W, "s39_s9c_report.txt"))
A("DONE")
