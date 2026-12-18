# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s508_compare_methods.R for the 2026-11 BIB submission;
# new in v1.2.0 -- the deconvolution branch did not exist in v1.1.0.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# s508_compare_methods.R
# Merge adipocyte fractions from MuSiC / BayesPrism / CIBERSORTx on GSE221492 and
# compare them with each other and with two method-free references: the 6-gene
# score and adipocyte marker expression (ADIPOQ / PLIN1 / FABP4 / CIDEC / LEP).
#
# Tolerant by design: BayesPrism and CIBERSORTx outputs are optional, so the table
# can be refreshed at any point without failing on a missing method.
#
# Writes: methods_comparison.csv, methods_comparison.txt

# paths -- repository layout, see DATA_SOURCES.md
DATA <- Sys.getenv("LPS_DATA_ROOT", ".")
RES  <- file.path(DATA, "results")

suppressMessages({ library(data.table) })

OUT <- RES
CSX <- RES   # results/ ; the authoring machine read CIBERSORTx output from a separate ASCII folder
BULK <- file.path(DATA, "data", "GSE221492_bulk", "raw", "GSE221492_bulk_LPS_atlas_raw_counts_matrix.tsv.gz")

# ---- MuSiC (always present) ------------------------------------------------
d <- fread(file.path(OUT, "music5_gse221492.csv"))
setnames(d, "Adipocyte", "music")
d <- d[, .(sample, comp, patient, score, music)]

# ---- BayesPrism (optional) -------------------------------------------------
f <- file.path(OUT, "bp_frac_gse221492.csv")
if (file.exists(f)) {
  bp <- fread(f)
  setnames(bp, "Adipocyte", "bayes")
  d <- merge(d, bp[, .(sample, bayes)], by = "sample", all.x = TRUE)
  cat("BayesPrism: merged", sum(!is.na(d$bayes)), "samples\n")
} else cat("BayesPrism: not available yet\n")

# ---- CIBERSORTx (optional) -------------------------------------------------
f2 <- list.files(CSX, pattern = "CIBERSORTx_Results.*\\.txt$", full.names = TRUE)
if (length(f2)) {
  cs <- fread(f2[1], sep = "\t")
  setnames(cs, 1, "sample")
  setnames(cs, "Adipocyte", "cibersortx")
  d <- merge(d, cs[, .(sample, cibersortx)], by = "sample", all.x = TRUE)
  cat("CIBERSORTx: merged", sum(!is.na(d$cibersortx)), "samples\n")
} else cat("CIBERSORTx: results not present\n")

# ---- method-free references ------------------------------------------------
b <- fread(BULK)
setnames(b, 1:2, c("ENSEMBL", "SYMBOL"))
b <- b[!is.na(SYMBOL) & SYMBOL != ""]
b <- b[, lapply(.SD, function(x) sum(as.numeric(x))), by = SYMBOL]
m <- as.matrix(b[, -c(1, 2)]); rownames(m) <- b$SYMBOL
m[!is.finite(m)] <- 0                       # 9 columns carry non-numeric entries
cpm <- t(t(m) / colSums(m)) * 1e6
mk  <- intersect(c("ADIPOQ", "PLIN1", "FABP4", "CIDEC", "LEP"), rownames(cpm))
d[, ADIPOQ := log2(cpm["ADIPOQ", sample] + 1)]
d[, marker := colMeans(t(scale(t(log2(cpm[mk, , drop = FALSE] + 1)))))[sample]]

methods <- intersect(c("music", "bayes", "cibersortx"), names(d))
fwrite(d, file.path(OUT, "methods_comparison.csv"))

sink(file.path(OUT, "methods_comparison.txt"))
cat("GSE221492, n =", nrow(d), "samples\n")
cat("methods available:", paste(methods, collapse = ", "), "\n\n")

cat("zero estimates per method:\n")
for (k in methods) cat(sprintf("  %-11s %2d/%2d\n", k, sum(d[[k]] == 0, na.rm = TRUE), nrow(d)))
cat("\nmean by compartment:\n")
mt <- d[, lapply(.SD, mean, na.rm = TRUE), by = comp,
        .SDcols = c(methods, "score", "ADIPOQ")]
num <- setdiff(names(mt), "comp")
mt[, (num) := lapply(.SD, function(x) round(x, 3)), .SDcols = num]
print(mt[order(comp)])

cat("\npairwise Spearman between methods:\n")
if (length(methods) > 1) print(round(cor(d[, ..methods], use = "pairwise.complete.obs",
                                         method = "spearman"), 3))
cat("\nSpearman vs method-free references:\n")
tab <- sapply(c("score", "ADIPOQ"), function(r)
  sapply(methods, function(k) cor(d[[k]], d[[r]], method = "spearman", use = "complete.obs")))
print(round(tab, 3))
sink()
cat("done\n")
