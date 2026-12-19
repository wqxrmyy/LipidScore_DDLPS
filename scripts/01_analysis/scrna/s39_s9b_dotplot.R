# ============================================================
# Step 9b · Fig5 Panel C (dot plot) expression layer preparation
# Source: s39_seurat.s6.rds (normalized data layer; scale.data has been released in Step 6)
# Output: fig5_data/dotplot_genes.csv - L1 cell type × 6 component genes
# pct_exp (proportion of expressing cells, data > 0) and mean_exp (expm1 mean, that is, non-log scale mean expression)
# ⚠️ Only use 6 bulk genes of the same style (SREBF1/SCD/HMGCR/ACLY/PPARG/FASN), no additional additions or deletions
# ============================================================
suppressWarnings(suppressMessages({library(Seurat); library(Matrix); library(jsonlite)}))
W    <- file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work")
OUTD <- file.path(W, "p5_figures", "fig5_data")
dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)

GENES <- c("SREBF1", "SCD", "HMGCR", "ACLY", "PPARG", "FASN")
REP <- character(); A <- function(...) { l <- paste(...); cat(l, "\n"); REP <<- c(REP, l) }

A("=== Step 9b · Dot plot expression layer ===")
obj <- readRDS(file.path(W, "s39_seurat.s6.rds"))
A("Number of cells:", ncol(obj), "| Number of genes:", nrow(obj))

miss <- setdiff(GENES, rownames(obj))
stopifnot(length(miss) == 0)
A("All 6 genes are in the library ✓")

# L1 cell type listing detection (to prevent incorrect listing from memory)
md <- obj@meta.data
cand <- c("L1", "celltype", "cell_type", "L1_annot")
hit <- cand[cand %in% colnames(md)]
A("Available L1 columns in meta:", paste(hit, collapse = ", "))
stopifnot(length(hit) >= 1)
l1col <- hit[1]
grp <- as.character(md[[l1col]])
A("Number of L1 categories:", length(unique(grp)))

# Normalized expression (data layer)
mat <- GetAssayData(obj, assay = "RNA", layer = "data")[GENES, , drop = FALSE]
mat <- as(mat, "dgCMatrix")
A("Extract matrix:", nrow(mat), "×", ncol(mat), "| Non-zero yuan:", length(mat@x))

rows <- list()
for (g in GENES) {
  v <- mat[g, ]
  for (cl in sort(unique(grp))) {
    sel <- grp == cl
    x <- v[sel]
    rows[[length(rows) + 1]] <- data.frame(
      gene = g, celltype = cl,
      n_cells = sum(sel),
      pct_exp = 100 * mean(x > 0),
      mean_exp = mean(expm1(x)),          # Non-log scale mean expression (Seurat DotPlot convention)
      mean_log = mean(x),                 # Logarithmic scale mean (for future reference)
      stringsAsFactors = FALSE)
  }
}
df <- do.call(rbind, rows)

# Perform a class number cross-check with the cell-by-cell scoring table (to prevent L1 convention and Python side drift)
cs <- read.csv(file.path(W, "s6", "cell_scores.csv.gz"), stringsAsFactors = FALSE)
stopifnot(nrow(cs) == ncol(obj))
l1_py <- sort(unique(cs$L1)); l1_r <- sort(unique(grp))
A("L1 Category (R):", paste(l1_r, collapse = " | "))
A("Is it the same set as cell_scores$L1 on the Python side:", identical(l1_py, l1_r))
stopifnot(identical(l1_py, l1_r))
stopifnot(identical(sort(cs$barcode), sort(colnames(obj))))

write.csv(df, file.path(OUTD, "dotplot_genes.csv"), row.names = FALSE,
          fileEncoding = "utf-8")
A("→ dotplot_genes.csv  ", nrow(df), "row =", length(GENES), "Gene ×", length(l1_r), "kind")

# Key readings (for verification in figure annotations)
sub <- df[df$celltype == "Normal adipocytes", ]
A("6 genes for Normal adipocytes pct_exp:")
for (i in seq_len(nrow(sub))) A(sprintf("   %-7s %5.1f%%  mean_exp=%.3f", sub$gene[i], sub$pct_exp[i], sub$mean_exp[i]))
ord <- sapply(GENES, function(g) df$pct_exp[df$gene == g][which.max(df$pct_exp[df$gene == g])])
A("Cell type with the highest pct_exp for each gene:")
for (i in seq_along(GENES)) A(sprintf("   %-7s -> %s", GENES[i],
   df$celltype[df$gene == GENES[i]][which.max(df$pct_exp[df$gene == GENES[i]])]))

writeLines(REP, file.path(W, "s39_s9b_report.txt"))
A("DONE")
