# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s514b_lopo.R for the 2026-11 BIB submission;
# new in v1.2.0 -- the deconvolution branch did not exist in v1.1.0.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# s514b_lopo.R (v2) -- leave-one-patient-out deconvolution, GSE221492
# 22/53 bulk samples come from 16 of the 17 scRNA reference donors.
# For those samples the reference contains their own cells => not independent.

# paths -- repository layout, see DATA_SOURCES.md
DATA <- Sys.getenv("LPS_DATA_ROOT", ".")
RES  <- file.path(DATA, "results")

suppressMessages({
  library(Matrix); library(data.table); library(SingleCellExperiment); library(MuSiC)
})
REF  <- file.path(RES, "ref_sce.rds")
BULK <- file.path(DATA, "data", "GSE221492_bulk", "raw", "GSE221492_bulk_LPS_atlas_raw_counts_matrix.tsv.gz")
OUT  <- RES

sce <- readRDS(REF)
map <- c(Adipocyte="Adipocyte", AdipoDiff="AdipoDiff", Tumour="Tumour",
         T_NK="Immune", B_plasma="Immune", Myeloid="Immune", Mast="Immune",
         Endothelial="Stromal", Pericyte_meso="Stromal", RBC="Stromal")
sce$ct <- factor(map[as.character(sce$cellType)])

b <- fread(BULK); setnames(b, 1:2, c("ENSEMBL","SYMBOL"))
b <- b[!is.na(SYMBOL) & SYMBOL != ""]
b <- b[, lapply(.SD, function(x) sum(as.numeric(x))), by = SYMBOL]
mat <- as.matrix(b[, -c(1,2)]); rownames(mat) <- b$SYMBOL
storage.mode(mat) <- "double"; mat[!is.finite(mat)] <- 0
mat <- mat[rowSums(mat) > 0, ]
cpm <- t(t(mat)/colSums(mat))*1e6
cpm <- cpm[intersect(rownames(cpm), rownames(sce)), ]
saveRDS(cpm, file.path(OUT, "bulk_cpm.rds"))

GENES <- c("SREBF1","SCD","HMGCR","ACLY","PPARG","FASN")
score <- colMeans(t(scale(t(log2(cpm[GENES, ]+1)))))

pats <- sort(unique(sub("_.*$","", colnames(cpm))), method="radix")
pats <- pats[order(as.integer(sub("P","",pats)))]
cat("bulk patients:", length(pats), "| ref donors:", length(unique(sce$sample)), "\n")

res <- list()
for (p in pats) {
  cols <- colnames(cpm)[startsWith(colnames(cpm), paste0(p, "_"))]
  leaked <- p %in% unique(sce$sample)
  sce_sub <- if (leaked) sce[, sce$sample != p] else sce
  m <- cpm[, cols, drop = FALSE]
  dup <- FALSE
  if (ncol(m) == 1L) { m <- cbind(m, m); colnames(m) <- c(cols, paste0(cols,"_dup")); dup <- TRUE }
  t0 <- Sys.time()
  pr <- tryCatch(music_prop(bulk.mtx = m, sc.sce = sce_sub, clusters = "ct",
                            samples = "sample", verbose = FALSE),
                 error = function(e) { cat("  FAIL", p, conditionMessage(e), "\n"); NULL })
  if (is.null(pr)) next
  w <- pr$Est.prop.weighted
  if (is.null(dim(w))) w <- matrix(w, nrow = 1, dimnames = list(cols[1], names(w)))
  w <- w[cols, , drop = FALSE]
  res[[p]] <- data.table(sample = rownames(w), as.data.table(w),
                         score = score[rownames(w)], leaked = leaked,
                         donors = length(unique(sce_sub$sample)))
  cat(sprintf("  %-4s %-5s n=%d donors=%2d %.0fs%s\n", p, ifelse(leaked,"LOPO","full"),
              nrow(w), length(unique(sce_sub$sample)),
              as.numeric(difftime(Sys.time(), t0, units="secs")),
              ifelse(dup," [duplicated col]","")))
}
d <- rbindlist(res, use.names = TRUE)
d[, comp := sub("^.*_","",sample)][, patient := sub("_.*$","",sample)]
fwrite(d, file.path(OUT, "music5_lopo_gse221492.csv"))
cat("samples recovered:", nrow(d), "of 53 | leaked:", sum(d$leaked), "\n")
