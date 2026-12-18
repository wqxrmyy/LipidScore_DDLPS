# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s506_bayesprism_benchmark.R for the 2026-11 BIB submission;
# new in v1.2.0 -- the deconvolution branch did not exist in v1.1.0.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# s506_bayesprism_benchmark.R
# Stage 2 of the ground-truth benchmark: BayesPrism on the exact mixtures written by
# s504 v4, against the same 13-patient reference, so MuSiC / BayesPrism / (CIBERSORTx)
# are compared on one truth table.
#
# BayesPrism must run the full pipeline (update.gibbs = TRUE): with
# update.gibbs = FALSE the object has no posterior.theta_f and
# get.fraction(which.theta = "final") fails after the whole Gibbs run.
# The fitted object is saved before any post-processing so a downstream error
# cannot destroy 40+ minutes of compute again.

# paths -- repository layout, see DATA_SOURCES.md
RES  <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "results")

suppressMessages({
  library(Matrix); library(data.table); library(SingleCellExperiment); library(BayesPrism)
})

OUT <- RES
NC  <- 6

ref  <- readRDS(file.path(OUT, "ref_holdout.rds"))
sim  <- readRDS(file.path(OUT, "sim_counts.rds"))
tr   <- fread(file.path(OUT, "sim_truth.csv"))

sc <- t(counts(ref))                                   # cells x genes
bk <- t(sim)                                           # samples x genes
common <- intersect(colnames(bk), colnames(sc))
cat("common genes:", length(common), "\n")
sc <- sc[, common]; bk <- bk[, common]

bp <- new.prism(reference = sc, mixture = bk, input.type = "count.matrix",
                cell.type.labels = as.character(ref$ct),
                cell.state.labels = as.character(ref$ct),
                key = NULL, outlier.cut = 0.01, outlier.fraction = 0.1)
saveRDS(bp, file.path(OUT, "bp_bench_prism.rds"))

cat("run ...\n"); t0 <- Sys.time()
res <- run.prism(bp, n.cores = NC, update.gibbs = TRUE)
cat("elapsed min:", round(difftime(Sys.time(), t0, units = "mins"), 1), "\n")
saveRDS(res, file.path(OUT, "bp_bench_obj.rds"))

frac <- get.fraction(res, which.theta = "final", state.or.type = "type")
saveRDS(frac, file.path(OUT, "bp_bench_frac.rds"))

ev <- merge(tr, data.table(sample = rownames(frac),
                           bayes = as.numeric(frac[, "Adipocyte"])), by = "sample")
ev <- ev[order(patient, true, rep)]
fwrite(ev, file.path(OUT, "benchmark_bayes.csv"))

e <- ev$bayes - ev$true
sink(file.path(OUT, "benchmark_bayes.txt"))
cat("BayesPrism, pseudobulk benchmark (reference excludes held-out patients)\n")
cat("mixtures:", nrow(ev), "\n")
cat(sprintf("RMSE = %.3f  bias = %+.3f  r = %.3f  slope = %.2f\n\n",
            sqrt(mean(e^2)), mean(e), cor(ev$true, ev$bayes),
            coef(lm(bayes ~ true, data = ev))[2]))
cat("mean signed error by true fraction:\n"); print(round(tapply(e, ev$true, mean), 3))
cat("\nmean estimate by patient (overall):\n")
print(as.data.frame(ev[, .(true = mean(true), est = mean(bayes),
                           bias = mean(bayes - true)), by = patient]), digits = 3)
sink()
cat("done\n")
