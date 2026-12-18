# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s507_nnls_benchmark.R for the 2026-11 BIB submission;
# new in v1.2.0 -- the deconvolution branch did not exist in v1.1.0.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# s507_nnls_benchmark.R
# Control for s504: fit plain NNLS (no cross-subject weighting, no gene selection)
# on the same 72 ground-truth mixtures with the same 13-patient reference.
# Purpose: show whether the per-patient bias seen with MuSiC is a property of the
# data (signature transfer) or of MuSiC's weighting. If NNLS shows the same
# patient-level offsets, the bias is not method-specific.

# paths -- repository layout, see DATA_SOURCES.md
RES  <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "results")

suppressMessages({
  library(Matrix); library(data.table); library(SingleCellExperiment); library(nnls)
})

OUT <- RES
ref <- readRDS(file.path(OUT, "ref_holdout.rds"))
sim <- readRDS(file.path(OUT, "sim_counts.rds"))
tr  <- fread(file.path(OUT, "sim_truth.csv"))

# reference compartment profiles, per-cell CPM means (same space as s504)
cnt <- counts(ref); lib <- colSums(cnt)
cpm <- t(t(cnt) / lib) * 1e6
S <- sapply(split(seq_len(ncol(ref)), ref$ct), function(i) rowMeans(cpm[, i, drop = FALSE]))
g <- intersect(rownames(S), rownames(sim))
S <- S[g, ]; M <- sim[g, ]
Mn <- t(t(M) / colSums(M)) * 1e6

est <- t(sapply(seq_len(ncol(Mn)), function(j) {
  r <- nnls(S, Mn[, j]); x <- r$x / sum(r$x); setNames(x, colnames(S))
}))
rownames(est) <- colnames(Mn)

ev <- merge(tr, data.table(sample = rownames(est), nnls = est[, "Adipocyte"]),
            by = "sample")
ev <- ev[order(patient, true, rep)]
fwrite(ev, file.path(OUT, "benchmark_nnls.csv"))

e <- ev$nnls - ev$true
sink(file.path(OUT, "benchmark_nnls.txt"))
cat("plain NNLS, same 72 ground-truth mixtures\n")
cat(sprintf("RMSE = %.3f  bias = %+.3f  r = %.3f  slope = %.2f\n\n",
            sqrt(mean(e^2)), mean(e), cor(ev$true, ev$nnls),
            coef(lm(nnls ~ true, data = ev))[2]))
cat("mean signed error by true fraction:\n"); print(round(tapply(e, ev$true, mean), 3))
cat("\nmean estimate by patient:\n")
print(as.data.frame(ev[, .(true = mean(true), est = mean(nnls),
                           bias = mean(nnls - true)), by = patient]), digits = 3)
sink()
cat("done\n")
