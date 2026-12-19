# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s512_benchmark_cibersort.R for the 2026-11 BIB submission;
# new in v1.2.0 -- the deconvolution branch did not exist in v1.1.0.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# -*- coding: utf-8 -*-
# s512_benchmark_cibersort.R -- run CIBERSORT (nu-SVR) on the 72 ground-truth mixtures of s504
# Same mixtures and same truth as MuSiC / NNLS, so RMSE / bias / slope are directly comparable.
# No permutation test (the benchmark does not need p-values), so each sample is fitted at 3 nu values only.

# paths -- repository layout, see DATA_SOURCES.md
RES  <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "results")

suppressMessages({
  library(data.table); library(Matrix); library(e1071); library(SingleCellExperiment)
})

RES <- RES
SIG <- file.path(RES, "cibersortx", "signature_5ct.txt")
NUS <- c(0.25, 0.5, 0.75)

sig <- fread(SIG); setnames(sig, 1, "g")
X <- as.matrix(sig[, -1]); rownames(X) <- sig$g
X <- sweep(X, 2, colSums(X), "/")

sim <- readRDS(file.path(RES, "sim_counts.rds"))
tr  <- fread(file.path(RES, "sim_truth.csv"))
g   <- intersect(rownames(X), rownames(sim))
cat("genes:", length(g), " mixtures:", ncol(sim), "\n")
X <- X[g, , drop = FALSE]
S <- as.matrix(sim[g, , drop = FALSE])

fit_one <- function(y) {
  best <- NULL
  for (nu in NUS) {
    m <- tryCatch(svm(x = X, y = y, type = "nu-regression", kernel = "linear",
                      nu = nu, scale = FALSE), error = function(e) NULL)
    if (is.null(m)) next
    w <- as.numeric(t(m$coefs) %*% m$SV); w[w < 0] <- 0
    if (sum(w) <= 0) next
    w <- w / sum(w)
    yh <- as.numeric(X %*% w)
    e <- sqrt(mean((yh - y)^2))
    if (is.null(best) || e < best$rmse) best <- list(w = w, rmse = e)
  }
  best
}

t0 <- Sys.time()
res <- data.table(sample = colnames(S), A = NA_real_, r = NA_real_, rmse_fit = NA_real_)
for (j in seq_len(ncol(S))) {
  y <- S[, j]; y <- y / sum(y)
  f <- fit_one(y)
  if (is.null(f)) next
  res$A[j] <- f$w[which(colnames(X) == "Adipocyte")]
  res$r[j] <- cor(as.numeric(X %*% f$w), y)
  res$rmse_fit[j] <- f$rmse
}
cat(sprintf("elapsed %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

d <- merge(tr, res, by = "sample")
e <- d$A - d$true
out <- c(
  "CIBERSORT (nu-SVR) -- same 72 simulated mixtures as MuSiC / NNLS",
  sprintf("RMSE=%.3f  bias=%+.3f  r=%.3f  slope=%.2f",
          sqrt(mean(e^2)), mean(e), cor(d$true, d$A), coef(lm(A ~ true, data = d))[2]),
  sprintf("mean fit r=%.3f", mean(d$r, na.rm = TRUE)),
  "",
  "by patient:",
  capture.output(print(d[, .(true = round(mean(true), 3), est = round(mean(A), 3),
                             bias = round(mean(A - true), 3)), by = patient][order(patient)]))
)
writeLines(out, file.path(RES, "benchmark_cibersort.txt"), useBytes = TRUE)
cat(paste(out, collapse = "\n"), "\n")
fwrite(d, file.path(RES, "benchmark_cibersort_detail.csv"), eol = "\n")
