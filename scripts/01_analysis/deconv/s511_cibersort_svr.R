# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s511_cibersort_svr.R for the 2026-11 BIB submission;
# new in v1.2.0 -- the deconvolution branch did not exist in v1.1.0.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# -*- coding: utf-8 -*-
# s511_cibersort_svr.R —— 本地复现 CIBERSORT（nu-SVR）流程，避免网页作业
#
# 依据：Newman et al. Nat Methods 2015 的 CIBERSORT 算法
#   ① 签名矩阵按列归一到和为 1；② 每个样本用 linear kernel 的 nu-SVR 回归
#   ③ nu 在三值网格 {0.25, 0.5, 0.75} 上取 RMSE 最小者
#   ④ 系数截断负值后归一到和为 1；⑤ 用置换混合物的基因标签得到零分布 p 值
#
# 输入：cibersortx_input/signature_5ct.txt, mixture_GSE221492.txt（均为线性 CPM）
# 输出：results/CIBERSORTx_Results.txt（与网页版列序兼容）+ 汇总

# paths -- repository layout, see DATA_SOURCES.md
RES  <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "results")

suppressMessages({
  library(data.table)
  library(e1071)
})

IN   <- file.path(RES, "cibersortx")   # signature_5ct.txt, mixture_GSE221492.txt (from s505)
OUT  <- RES
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

NPERM <- 100L
NUS   <- c(0.25, 0.5, 0.75)
set.seed(20261125)

# ---- 读入 -------------------------------------------------------------------
sig <- fread(file.path(IN, "signature_5ct.txt"))
mix <- fread(file.path(IN, "mixture_GSE221492.txt"))
setnames(sig, 1, "GeneSymbol")
setnames(mix, 1, "GeneSymbol")
sig <- sig[!is.na(GeneSymbol) & GeneSymbol != ""]
mix <- mix[!is.na(GeneSymbol) & GeneSymbol != ""]
# 同一基因多行时求和
sig <- sig[, lapply(.SD, function(x) sum(as.numeric(x))), by = GeneSymbol]
mix <- mix[, lapply(.SD, function(x) sum(as.numeric(x))), by = GeneSymbol]

X <- as.matrix(sig[, -1]); rownames(X) <- sig$GeneSymbol
Y <- as.matrix(mix[, -1]); rownames(Y) <- mix$GeneSymbol
X[!is.finite(X)] <- 0
Y[!is.finite(Y)] <- 0
g <- intersect(rownames(X), rownames(Y))
X <- X[g, , drop = FALSE]
Y <- Y[g, , drop = FALSE]
cat("genes:", length(g), " types:", ncol(X), " samples:", ncol(Y), "\n")

# 列归一（相对丰度）
X <- sweep(X, 2, colSums(X), "/")
Y <- sweep(Y, 2, colSums(Y), "/")

CT <- colnames(X)

# ---- nu-SVR 核心 ------------------------------------------------------------
fit_svr <- function(X, y, nu) {
  m <- svm(x = X, y = y, type = "nu-regression", kernel = "linear",
           nu = nu, scale = FALSE, fitted = TRUE)
  w <- as.numeric(t(m$coefs) %*% m$SV)
  w[w < 0] <- 0
  if (sum(w) <= 0) w <- rep(1 / length(w), length(w)) else w <- w / sum(w)
  yhat <- as.numeric(X %*% w)
  list(w = w, yhat = yhat,
       rmse = sqrt(mean((yhat - y)^2)),
       r = suppressWarnings(cor(yhat, y)))
}

deconv_one <- function(y, nperm = NPERM) {
  best <- NULL
  for (nu in NUS) {
    f <- tryCatch(fit_svr(X, y, nu), error = function(e) NULL)
    if (is.null(f)) next
    if (is.null(best) || f$rmse < best$rmse) { best <- f; best$nu <- nu }
  }
  if (is.null(best)) return(NULL)
  # 置换零分布：打乱混合物基因标签，固定最优 nu 重拟合
  nullr <- numeric(nperm)
  for (b in seq_len(nperm)) {
    fp <- tryCatch(fit_svr(X, sample(y), best$nu), error = function(e) NULL)
    nullr[b] <- if (is.null(fp)) NA_real_ else fp$r
  }
  pv <- (sum(nullr >= best$r, na.rm = TRUE) + 1) / (sum(!is.na(nullr)) + 1)
  list(w = best$w, r = best$r, rmse = best$rmse, p = pv, nu = best$nu)
}

# ---- 主循环 -----------------------------------------------------------------
t0 <- Sys.time()
res <- matrix(NA_real_, nrow = ncol(Y), ncol = length(CT) + 4,
              dimnames = list(colnames(Y), c(CT, "Correlation", "RMSE", "P-value", "nu")))
for (j in seq_len(ncol(Y))) {
  s <- colnames(Y)[j]
  out <- deconv_one(Y[, j])
  if (is.null(out)) { cat("FAIL:", s, "\n"); next }
  res[s, CT] <- out$w
  res[s, "Correlation"] <- out$r
  res[s, "RMSE"] <- out$rmse
  res[s, "P-value"] <- out$p
  res[s, "nu"] <- out$nu
  if (j %% 10 == 0) cat(sprintf("  %d/%d %s r=%.3f p=%.3f  (%.1f min)\n",
                                j, ncol(Y), s, out$r, out$p,
                                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
cat(sprintf("elapsed: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# ---- 输出（列序与网页版一致） ------------------------------------------------
df <- data.frame(Mixture = rownames(res), res[, c(CT, "Correlation", "RMSE", "P-value")],
                 check.names = FALSE, stringsAsFactors = FALSE)
fwrite(df, file.path(OUT, "CIBERSORTx_Results.txt"), sep = "\t", quote = FALSE, eol = "\n")

comp <- sub("^.*_", "", df$Mixture)
summ <- data.frame(compartment = sort(unique(comp)), n = NA, Adipocyte_mean = NA,
                   Adipocyte_median = NA, r_mean = NA, p_sig = NA, stringsAsFactors = FALSE)
for (i in seq_len(nrow(summ))) {
  k <- summ$compartment[i]
  sel <- comp == k
  summ$n[i] <- sum(sel)
  summ$Adipocyte_mean[i] <- mean(df$Adipocyte[sel])
  summ$Adipocyte_median[i] <- median(df$Adipocyte[sel])
  summ$r_mean[i] <- mean(df$Correlation[sel])
  summ$p_sig[i] <- sum(df[["P-value"]][sel] < 0.05)
}
fwrite(summ, file.path(OUT, "cibersort_local_summary.csv"), eol = "\n")

lines <- c(
  "CIBERSORT (nu-SVR) local run -- GSE221492",
  sprintf("signature: %d genes x %d types; mixture: %d samples", length(g), ncol(X), ncol(Y)),
  sprintf("nu grid: %s ; permutation: %d ; seed: 20261125", paste(NUS, collapse = ", "), NPERM),
  sprintf("mean r = %.3f ; median r = %.3f ; mean RMSE = %.3f",
          mean(df$Correlation), median(df$Correlation), mean(df$RMSE)),
  sprintf("samples with p < 0.05: %d / %d", sum(df[["P-value"]] < 0.05), nrow(df)),
  sprintf("zero adipocyte calls: %d / %d", sum(df$Adipocyte == 0), nrow(df)),
  sprintf("elapsed: %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
)
writeLines(lines, file.path(OUT, "cibersort_local_summary.txt"), useBytes = TRUE)
cat(paste(lines, collapse = "\n"), "\n")
cat("rowSums check (should be ~1):", range(rowSums(df[, CT])), "\n")
