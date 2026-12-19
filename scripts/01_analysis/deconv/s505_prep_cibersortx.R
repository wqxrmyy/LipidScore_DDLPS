# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s505_prep_cibersortx.R for the 2026-11 BIB submission;
# new in v1.2.0 -- the deconvolution branch did not exist in v1.1.0.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# s505_prep_cibersortx.R
# Build CIBERSORTx web-tool inputs from exactly the same reference and bulk matrix
# used by MuSiC (s502) and BayesPrism (s503), so the three methods are comparable
# sample-for-sample and compartment-for-compartment.
#
# Outputs (written to results/cibersortx/; s511 and s512 read them from there):
#   signature_5ct.txt   genes x 5 compartments, linear space (mean CPM)
#   signature_10ct.txt  genes x 10 cell classes, linear space (sensitivity job)
#   mixture_GSE221492.txt  genes x 53 samples, linear space (CPM)
#   cibersortx_prep_summary.txt

# paths -- repository layout, see DATA_SOURCES.md
DATA <- Sys.getenv("LPS_DATA_ROOT", ".")
RES  <- file.path(DATA, "results")

suppressMessages({
  library(Matrix); library(data.table); library(SingleCellExperiment)
})

REF  <- file.path(RES, "ref_sce.rds")
BULK <- file.path(DATA, "data", "GSE221492_bulk", "raw", "GSE221492_bulk_LPS_atlas_raw_counts_matrix.tsv.gz")
OUT  <- file.path(RES, "cibersortx")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

sce <- readRDS(REF)

# ---- bulk: counts -> CPM, genes x samples ---------------------------------
b <- fread(BULK)
setnames(b, 1:2, c("ENSEMBL", "SYMBOL"))
b <- b[!is.na(SYMBOL) & SYMBOL != ""]
b <- b[, lapply(.SD, function(x) sum(as.numeric(x))), by = SYMBOL]
sym <- b$SYMBOL
bk  <- t(as.matrix(b[, -c(1, 2)])); colnames(bk) <- sym
bk[!is.finite(bk)] <- 0
bk <- bk[, colSums(bk) > 0, drop = FALSE]
# bk is samples x genes: each sample is divided by its own row sum (colSums(bk) was
# mistakenly used earlier; it sums each gene across samples and would normalise every gene row to 1e6)
cpm_bulk <- bk / rowSums(bk) * 1e6            # samples x genes, each row sums to 1e6

# ---- signature: mean per-cell CPM within each label -----------------------
cnt <- counts(sce)
lib <- colSums(cnt)
cpm_cell <- t(t(cnt) / lib) * 1e6              # genes x cells

mk_sig <- function(labels, fname) {
  agg <- sapply(split(seq_len(ncol(cpm_cell)), labels), function(i)
    rowMeans(cpm_cell[, i, drop = FALSE]))
  # keep genes that are (a) measurable in the mixture and (b) not silent everywhere
  keep <- intersect(rownames(agg), colnames(cpm_bulk))
  agg  <- agg[keep, , drop = FALSE]
  agg  <- agg[rowMeans(agg) > 0.5, , drop = FALSE]
  out  <- data.table(GeneSymbol = rownames(agg), as.data.table(agg))
  fwrite(out, file.path(OUT, fname), sep = "\t", quote = FALSE, eol = "\n")
  cat(fname, ": ", nrow(agg), " genes x ", ncol(agg), " cell types  [",
      paste(colnames(agg), collapse = ", "), "]\n", sep = "")
  invisible(agg)
}

# 10-class labels as stored in the reference (cellType = fine label)
lab10 <- as.character(sce$cellType)

# 5-compartment labels identical to MuSiC / BayesPrism
map5 <- c(Adipocyte = "Adipocyte", AdipoDiff = "AdipoDiff", Tumour = "Tumour",
          T_NK = "Immune", B_plasma = "Immune", Myeloid = "Immune",
          Mast = "Immune", Endothelial = "Stromal", Pericyte_meso = "Stromal",
          RBC = "Stromal")
lab5 <- map5[lab10]

sig5  <- mk_sig(lab5,  "signature_5ct_full.txt")
sig10 <- mk_sig(lab10, "signature_10ct_full.txt")

# CIBERSORTx runs a 3-fold CV over 100 nu values per sample with nu-SVR; a
# 15k-gene signature makes that impractically slow. Emit a compact version that
# keeps the genes carrying the cell-type signal: rank by variance across
# compartment means (on log scale, so highly expressed housekeeping genes do not
# dominate) and take the top 5,000.
compact <- function(agg, n = 5000, fname) {
  v <- apply(log2(agg + 1), 1, var)
  keep <- names(sort(v, decreasing = TRUE))[seq_len(min(n, length(v)))]
  out <- data.table(GeneSymbol = keep, as.data.table(agg[keep, , drop = FALSE]))
  fwrite(out, file.path(OUT, fname), sep = "\t", quote = FALSE, eol = "\n")
  cat(fname, ": ", length(keep), " genes x ", ncol(agg), " cell types\n", sep = "")
  invisible(keep)
}
keep5 <- compact(sig5, 5000, "signature_5ct.txt")

# cells behind each signature column (for the Methods section)
tab5 <- as.data.table(table(lab5))
fwrite(tab5, file.path(OUT, "signature_5ct_cellcounts.tsv"), sep = "\t", eol = "\n")

# ---- mixture: genes x samples, linear CPM --------------------------------
genes <- intersect(keep5, colnames(cpm_bulk))
mix <- t(cpm_bulk[, genes])
mix <- as.data.table(mix, keep.rownames = "GeneSymbol")
fwrite(mix, file.path(OUT, "mixture_GSE221492.txt"), sep = "\t", quote = FALSE, eol = "\n")

sink(file.path(OUT, "cibersortx_prep_summary.txt"))
cat("reference cells:", ncol(sce), " patients:", length(unique(sce$sample)), "\n")
cat("mixture samples:", nrow(cpm_bulk), " genes:", ncol(cpm_bulk), "\n")
cat("signature 5ct full genes:", nrow(sig5), " cols:", paste(colnames(sig5), collapse = ","), "\n")
cat("signature 5ct shipped genes:", length(keep5), "\n")
cat("signature 10ct genes:", nrow(sig10), " cols:", paste(colnames(sig10), collapse = ","), "\n")
cat("mixture genes:", length(genes), "\n")
cat("\ncell counts per 5ct compartment:\n"); print(tab5)
cat("\nmixture sample names:\n"); cat(paste(rownames(cpm_bulk), collapse = "\n"), "\n")
sink()
cat("done\n")
