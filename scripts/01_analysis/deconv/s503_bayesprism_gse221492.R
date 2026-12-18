# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s503_bayesprism_gse221492.R for the 2026-11 BIB submission;
# new in v1.2.0 -- the deconvolution branch did not exist in v1.1.0.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# s503_bayesprism_gse221492.R  (v2, 2026-11-25)
# BayesPrism deconvolution of GSE221492 with the GSE221493 reference (5 compartments).
#
# v2 fix: v1 ran update.gibbs = FALSE, so posterior.theta_f was NULL and
# get.fraction(which.theta = "final") aborted after 27 min of compute, losing
# the object. Now: full two-pass pipeline (reference update + final Gibbs),
# and every expensive object is written to disk the moment it exists.
#
# Writes: bp_prism.rds, bp_obj.rds, bp_frac_gse221492.csv, bp_summary.txt

# paths -- repository layout, see DATA_SOURCES.md
DATA <- Sys.getenv("LPS_DATA_ROOT", ".")
RES  <- file.path(DATA, "results")

suppressMessages({
  library(Matrix); library(data.table); library(SingleCellExperiment)
  library(BayesPrism)
})

REF  <- file.path(RES, "ref_sce.rds")
BULK <- file.path(DATA, "data", "GSE221492_bulk", "raw", "GSE221492_bulk_LPS_atlas_raw_counts_matrix.tsv.gz")
OUT  <- RES
NC   <- 4

sce <- readRDS(REF)
map <- c(Adipocyte = "Adipocyte", AdipoDiff = "AdipoDiff", Tumour = "Tumour",
         T_NK = "Immune", B_plasma = "Immune", Myeloid = "Immune", Mast = "Immune",
         Endothelial = "Stromal", Pericyte_meso = "Stromal", RBC = "Stromal")
cell_type <- factor(map[as.character(sce$cellType)])

sc <- t(counts(sce))                      # cells x genes, integer counts

b <- fread(BULK)
setnames(b, 1:2, c("ENSEMBL", "SYMBOL"))
b <- b[!is.na(SYMBOL) & SYMBOL != ""]
b <- b[, lapply(.SD, function(x) sum(as.numeric(x))), by = SYMBOL]
sym <- b$SYMBOL
bk <- t(as.matrix(b[, -c(1, 2)])); colnames(bk) <- sym
bk[!is.finite(bk)] <- 0
bk <- bk[, colSums(bk) > 0, drop = FALSE]

common <- intersect(colnames(bk), colnames(sc))
cat("common genes:", length(common), "\n")
sc <- sc[, common]; bk <- bk[, common]

cat("prism construction ...\n")
bp <- new.prism(
  reference = sc, mixture = bk,
  input.type = "count.matrix",
  cell.type.labels = as.character(cell_type),
  cell.state.labels = as.character(cell_type),
  key = NULL,
  outlier.cut = 0.01, outlier.fraction = 0.1
)
saveRDS(bp, file.path(OUT, "bp_prism.rds"))
cat("prism saved; mixture", paste(dim(bk), collapse = " x "), "\n")

cat("run (full pipeline) ...\n")
t0 <- Sys.time()
res <- run.prism(bp, n.cores = NC, update.gibbs = TRUE)
cat("elapsed min:", round(difftime(Sys.time(), t0, units = "mins"), 1), "\n")
saveRDS(res, file.path(OUT, "bp_obj.rds"))

frac <- get.fraction(res, which.theta = "final", state.or.type = "type")
saveRDS(frac, file.path(OUT, "bp_frac.rds"))
fwrite(as.data.table(frac, keep.rownames = "sample"),
       file.path(OUT, "bp_frac_gse221492.csv"))

# same score definition used for MuSiC so the two are directly comparable
GENES <- c("SREBF1", "SCD", "HMGCR", "ACLY", "PPARG", "FASN")
cpm <- t(t(bk) / colSums(bk)) * 1e6
score <- rowMeans(scale(log2(cpm[, GENES] + 1)))

d <- data.table(sample = rownames(frac),
                Adipocyte = frac[, "Adipocyte"],
                score = score[rownames(frac)])
sink(file.path(OUT, "bp_summary.txt"))
cat("n =", nrow(d), "\n")
cat("adipocyte fraction summary:\n"); print(summary(d$Adipocyte))
cat("zero estimates:", sum(d$Adipocyte == 0), "\n")
for (m in c("spearman", "pearson")) {
  ct <- cor.test(d$score, d$Adipocyte, method = m)
  cat(sprintf("%s rho/r = %.3f, P = %.3g\n", m, ct$estimate, ct$p.value))
}
cat("R2 =", round(summary(lm(score ~ Adipocyte, data = d))$r.squared, 3), "\n")
comp <- sub("^.*_", "", d$sample)
cat("mean adipocyte by compartment:\n"); print(round(tapply(d$Adipocyte, comp, mean), 3))
sink()
cat("done\n")
