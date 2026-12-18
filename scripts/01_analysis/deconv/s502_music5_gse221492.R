# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s502_music5_gse221492.R for the 2026-11 BIB submission;
# new in v1.2.0 -- the deconvolution branch did not exist in v1.1.0.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# s502_music5_gse221492.R
# MuSiC with 5 compartments (Adipocyte / AdipoDiff / Tumour / Immune / Stromal)
# on GSE221492 bulk; relates the six-gene score to the adipocyte fraction.
# Writes: music5_gse221492.csv, music5_summary.txt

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
map <- c(Adipocyte = "Adipocyte", AdipoDiff = "AdipoDiff", Tumour = "Tumour",
         T_NK = "Immune", B_plasma = "Immune", Myeloid = "Immune", Mast = "Immune",
         Endothelial = "Stromal", Pericyte_meso = "Stromal", RBC = "Stromal")
sce$ct <- factor(map[as.character(sce$cellType)])

b <- fread(BULK)
setnames(b, 1:2, c("ENSEMBL", "SYMBOL"))
b <- b[!is.na(SYMBOL) & SYMBOL != ""]
b <- b[, lapply(.SD, function(x) sum(as.numeric(x))), by = SYMBOL]
sym <- b$SYMBOL
mat <- as.matrix(b[, -c(1, 2)]); rownames(mat) <- sym
mat[!is.finite(mat)] <- 0
mat <- mat[rowSums(mat) > 0, ]
cpm <- t(t(mat) / colSums(mat)) * 1e6
cpm <- cpm[intersect(rownames(cpm), rownames(sce)), ]

p <- music_prop(bulk.mtx = cpm, sc.sce = sce, clusters = "ct", samples = "sample", verbose = FALSE)
w <- p$Est.prop.weighted
saveRDS(w, file.path(OUT, "music5_prop.rds"))

GENES <- c("SREBF1", "SCD", "HMGCR", "ACLY", "PPARG", "FASN")
lg <- log2(cpm[GENES, ] + 1)
score <- colMeans(t(scale(t(lg))))

d <- data.table(sample = rownames(w), as.data.table(w), score = score[rownames(w)])
d[, comp := sub("^.*_", "", sample)]
d[, patient := sub("_.*$", "", sample)]
fwrite(d, file.path(OUT, "music5_gse221492.csv"))

sink(file.path(OUT, "music5_summary.txt"))
cat("n =", nrow(d), " samples\n\n")
cat("mean adipocyte fraction by compartment:\n")
print(round(tapply(d$Adipocyte, d$comp, mean), 3))
cat("\nzeros in Adipocyte:", sum(d$Adipocyte == 0), "of", nrow(d), "\n\n")

for (m in c("spearman", "pearson")) {
  ct <- cor.test(d$score, d$Adipocyte, method = m)
  cat(sprintf("%s: rho/r = %.3f, P = %.3g\n", m, ct$estimate, ct$p.value))
}
fit <- lm(score ~ Adipocyte, data = d)
cat(sprintf("R2 = %.3f\n", summary(fit)$r.squared))

cat("\nper-compartment correlation (Spearman):\n")
print(d[, .(n = .N,
            rho = suppressWarnings(cor(score, Adipocyte, method = "spearman")),
            mean_frac = round(mean(Adipocyte), 3)), by = comp][order(-n)])
sink()
cat("done\n")
