# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s501_music_gse221492.R for the 2026-11 BIB submission;
# new in v1.2.0 -- the deconvolution branch did not exist in v1.1.0.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# s501_music_gse221492.R
# MuSiC deconvolution of GSE221492 bulk (53 samples) with the GSE221493 reference,
# then correlation of the six-gene lipid score with the estimated adipocyte fraction.

# paths -- repository layout, see DATA_SOURCES.md
DATA <- Sys.getenv("LPS_DATA_ROOT", ".")
RES  <- file.path(DATA, "results")

suppressMessages({
  library(Matrix); library(data.table); library(SingleCellExperiment)
  library(MuSiC); library(ggplot2)
})

REF <- file.path(RES, "ref_sce.rds")
BULK <- file.path(DATA, "data", "GSE221492_bulk", "raw", "GSE221492_bulk_LPS_atlas_raw_counts_matrix.tsv.gz")
OUT  <- RES

sce <- readRDS(REF)
cat("reference:", paste(dim(sce), collapse = " x "), "\n")

# ---- bulk ------------------------------------------------------------------
b <- fread(BULK)
setnames(b, 1:2, c("ENSEMBL", "SYMBOL"))
b <- b[!is.na(SYMBOL) & SYMBOL != ""]
b <- b[, lapply(.SD, function(x) sum(as.numeric(x))), by = SYMBOL]
sym <- b$SYMBOL
mat <- as.matrix(b[, -c(1, 2)]); rownames(mat) <- sym
mat[!is.finite(mat)] <- 0
mat <- mat[rowSums(mat) > 0, ]
cat("bulk:", paste(dim(mat), collapse = " x "), " NA:", sum(!is.finite(mat)), "\n")

# CPM (MuSiC expects a normalized, non-log matrix)
lib <- colSums(mat)
cpm <- t(t(mat) / lib) * 1e6

# keep genes shared with the reference
g <- intersect(rownames(cpm), rownames(sce))
cpm <- cpm[g, ]
cat("shared genes:", length(g), "\n")

# ---- MuSiC -----------------------------------------------------------------
t0 <- Sys.time()
prop <- music_prop(bulk.mtx = cpm, sc.sce = sce, clusters = "cellType",
                   samples = "sample", verbose = TRUE)
cat("elapsed:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")

w <- prop$Est.prop.weighted
saveRDS(w, file.path(OUT, "music_prop_gse221492.rds"))
fwrite(as.data.frame(w), file.path(OUT, "music_prop_gse221492.csv"), row.names = TRUE)

# ---- six-gene score (same definition as the manuscript) --------------------
GENES <- c("SREBF1", "SCD", "HMGCR", "ACLY", "PPARG", "FASN")
stopifnot(all(GENES %in% rownames(cpm)))
lg <- log2(cpm[GENES, ] + 1)
z  <- t(scale(t(lg)))
score <- colMeans(z)

# sample metadata from the column names: P<id>_DDLPS_<comp>
smeta <- data.table(sample = colnames(cpm))
smeta[, patient := sub("_.*$", "", sample)]
smeta[, comp := sub("^.*_", "", sample)]

d <- data.table(sample = rownames(w), adipocyte = w[, "Adipocyte"], score = score[rownames(w)])
d <- merge(d, smeta, by = "sample")
fwrite(d, file.path(OUT, "music_vs_score_gse221492.csv"))

ct <- cor.test(d$score, d$adipocyte, method = "spearman")
pt <- cor.test(d$score, d$adipocyte, method = "pearson")
cat(sprintf("Spearman rho = %.3f (P = %.3g)\n", ct$estimate, ct$p.value))
cat(sprintf("Pearson  r   = %.3f (P = %.3g)\n", pt$estimate, pt$p.value))

# paired DD vs WD
pv <- dcast(d, patient ~ comp, value.var = c("score", "adipocyte"))
print(pv)

p <- ggplot(d, aes(adipocyte, score)) +
  geom_point(aes(colour = comp), size = 2) +
  geom_smooth(method = "lm", se = FALSE, colour = "grey30") +
  labs(x = "MuSiC adipocyte fraction", y = "Six-gene lipid score") +
  theme_bw()
ggsave(file.path(OUT, "scatter_music_score.png"), p, width = 5, height = 4, dpi = 300)
cat("done\n")
