# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s514_qc_adj.R for the 2026-11 BIB submission;
# new in v1.2.0 -- the deconvolution branch did not exist in v1.1.0.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# s514_qc_adj.R -- technical-covariate diagnostics + depth-adjusted sensitivity

# paths -- repository layout, see DATA_SOURCES.md
DATA <- Sys.getenv("LPS_DATA_ROOT", ".")
RES  <- file.path(DATA, "results")

suppressMessages(library(data.table))
BULK <- file.path(DATA, "data", "GSE221492_bulk", "raw", "GSE221492_bulk_LPS_atlas_raw_counts_matrix.tsv.gz")
d <- fread(file.path(RES, "music5_gse221492.csv"))
b <- fread(BULK); setnames(b, 1:2, c("ENSEMBL","SYMBOL"))
b <- b[!is.na(SYMBOL) & SYMBOL != ""]
b <- b[, lapply(.SD, function(x) sum(as.numeric(x))), by = SYMBOL]
mat <- as.matrix(b[, -c(1,2)]); rownames(mat) <- b$SYMBOL
storage.mode(mat) <- "double"; mat[!is.finite(mat)] <- 0
mat <- mat[rowSums(mat) > 0, ]
lib <- colSums(mat); det <- colSums(mat > 0)
stopifnot(ncol(mat) == 53)
cpm <- t(t(mat)/lib)*1e6
lg  <- log2(cpm + 1)

q <- data.table(sample = colnames(mat), libM = lib/1e6, det = det)
d <- merge(d, q, by = "sample"); stopifnot(nrow(d) == 53)
cat(sprintf("lib %.2f-%.2f M (median %.2f) | detected %d-%d\n",
            min(d$libM), max(d$libM), median(d$libM), min(d$det), max(d$det)))

GENES <- c("SREBF1","SCD","HMGCR","ACLY","PPARG","FASN")
score_raw <- colMeans(t(scale(t(lg[GENES, d$sample]))))
Z <- cbind(log(d$libM), log(d$det))
lg_adj <- t(apply(lg[GENES, d$sample], 1, function(y) resid(lm(y ~ Z))))
score_adj <- colMeans(t(scale(t(lg_adj))))
d[, score := score_raw][, score_adj := score_adj]

cat("\n=== A. depth dependence of score and fraction ===\n")
for (cp in c("all","DD","WD","lipoma","fat")) {
  s <- if (cp=="all") d else d[comp==cp]
  if (nrow(s) < 5) next
  cat(sprintf("  %-6s n=%2d | r(score,logLib)=%+.3f P=%.2g | r(Adip,logLib)=%+.3f | r(score,logDet)=%+.3f\n",
      cp, nrow(s), cor(s$score, log(s$libM)), cor.test(s$score, log(s$libM))$p.value,
      cor(s$Adipocyte, log(s$libM)), cor(s$score, log(s$det))))
}

cat("\n=== B. raw vs depth-adjusted score, correlation with adipocyte ===\n")
pr <- function(x, lab, sub=NULL) {
  s <- if (is.null(sub)) d else d[eval(sub)]
  ct <- cor.test(s[[x]], s$Adipocyte)
  cat(sprintf("  %-34s n=%2d r=%+.3f P=%.3g R2=%.3f\n", lab, nrow(s), ct$estimate, ct$p.value, ct$estimate^2))
}
pr("score", "raw  score, all 53")
pr("score_adj", "adj  score, all 53")
pr("score", "raw  score, Adipocyte>0", quote(Adipocyte > 0))
pr("score_adj", "adj  score, Adipocyte>0", quote(Adipocyte > 0))
pr("score", "raw  score, WD only", quote(comp == "WD"))
pr("score_adj", "adj  score, WD only", quote(comp == "WD"))

cat("\n=== C. how much is between-compartment? ===\n")
cat(sprintf("  R2 score ~ Adipocyte        = %.3f\n", summary(lm(score ~ Adipocyte, d))$r.squared))
cat(sprintf("  R2 score ~ compartment      = %.3f\n", summary(lm(score ~ factor(comp), d))$r.squared))
cat(sprintf("  R2 score ~ Adipocyte + comp = %.3f\n", summary(lm(score ~ Adipocyte + factor(comp), d))$r.squared))
cat(sprintf("  R2 adjscore ~ Adipocyte     = %.3f\n", summary(lm(score_adj ~ Adipocyte, d))$r.squared))

cat("\n=== D. zero-inflation of the fraction ===\n")
print(d[, .(n=.N, zeros=sum(Adipocyte==0), mean_frac=round(mean(Adipocyte),3)), by=comp][order(-n)])
cat(sprintf("  overall zeros: %d/53 (%.0f%%)\n", sum(d$Adipocyte==0), 100*mean(d$Adipocyte==0)))

cat("\n=== E. compartment separation survives depth adjustment? ===\n")
auc <- function(v, a, b) { r <- rank(v); n1 <- sum(d$comp==a); n0 <- sum(d$comp==b)
  (sum(r[d$comp==b]) - n0*(n0+1)/2)/(n1*n0) }
cat(sprintf("  AUC(DD vs WD) raw = %.3f | adj = %.3f\n", auc(d$score,"DD","WD"), auc(d$score_adj,"DD","WD")))
fwrite(d, file.path(RES, "music5_qc_adj.csv"))
