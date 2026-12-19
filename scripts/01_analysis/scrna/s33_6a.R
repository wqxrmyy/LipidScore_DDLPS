## =============================================================================
## S33 · Fig6 6A: Projection of scores on single cells × RICTOR/CD36 co-localization (numbers first)
##  ---------------------------------------------------------------------------
## Basis: D26 §-Q3 (statistics only use RICTOR/CD36 + A-PPARG sensitivity analysis), Q4 (tumor cell main convention + sensitivity analysis)
## Input: _work/s39_seurat.s6.rds (including score_ams/score_aucell/L1-L3/bucket)
## Output: _work/s33_6a_*.csv / _work/s33_6a_report.txt
## Discipline: plan("sequential") under Windows; do not enable future
## =============================================================================
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })

W <- file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work")
LOG <- file.path(W, "s33_6a_report.txt")
if (file.exists(LOG)) file.remove(LOG)
A <- function(...) { s <- paste0(...); cat(s, "\n", sep = ""); cat(s, "\n", sep = "", file = LOG, append = TRUE) }

A("===============================================================================")
A("S33 6A  score projection x RICTOR/CD36 co-localization   ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
A("===============================================================================")

t0 <- Sys.time()
obj <- readRDS(file.path(W, "s39_seurat.s6.rds"))
A("dim = ", paste(dim(obj), collapse = " x "), "Loading time",
  round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), " s")
md <- obj[[]]
A("meta column:", paste(colnames(md), collapse = ", "))
A("")

## ---- Gene (ENSG has been verified; press symbol here to get it, the existence needs to be checked) ----
G <- c("RICTOR", "MTOR", "CD36", "PPARG", "FABP4", "ADIPOQ", "PLIN1",
       "SREBF1", "SCD", "HMGCR", "ACLY", "FASN")
miss <- setdiff(G, rownames(obj))
A("Gene presence:", if (!length(miss)) "All hits ✓" else paste0("★Missing", paste(miss, collapse = ", ")))
G <- intersect(G, rownames(obj))

expr <- as.matrix(t(GetAssayData(obj, assay = "RNA", layer = "data")[G, , drop = FALSE]))
A("Expression matrix (log1p CP10K):", nrow(expr), "cell x", ncol(expr), "Gene")
A("")

## ----Cell pool definition (Q4 main convention + sensitivity analysis)----
md$isTumor <- md$L1 == "Tumor cells"
pools <- list(
  tumor_all   = which(md$isTumor),
  tumor_noAd  = which(md$isTumor & md$L2 != "Adipo diff"),
  tumor_prog  = which(md$isTumor & md$L2 %in% c("Invasion", "Hypoxia", "Stemness", "ECM remodeling", "Angiogenesis", "Cycling cells")),
  adipo_diff  = which(md$L2 == "Adipo diff"),
  all_cells   = seq_len(nrow(md))
)
A("-- cell pool --")
for (k in names(pools)) A(sprintf("  %-12s %7d", k, length(pools[[k]])))
A("")

## ---- Score distribution: all cells vs tumor pool (response to Fig5 "Scores reside in rare normal adipocytes")----
A("-- Score distribution (AUCell / AddModuleScore) --")
A(sprintf("%-12s %8s %10s %10s %10s %10s %10s", "pool", "n", "auc_mean", "auc_med", "auc_p90", "ams_mean", "ams_med"))
for (k in names(pools)) {
  i <- pools[[k]]
  A(sprintf("%-12s %8d %10.4f %10.4f %10.4f %10.4f %10.4f", k, length(i),
            mean(md$score_aucell[i]), median(md$score_aucell[i]), quantile(md$score_aucell[i], .9),
            mean(md$score_ams[i]), median(md$score_ams[i])))
}
A("")
nk <- function(l2) sum(md$L2 == l2)
A("(Control) Normal adipocytes n =", nk("Normal adipocytes"),
  "  auc_mean = ", round(mean(md$score_aucell[md$L2 == "Normal adipocytes"]), 4),
  "｜Adipo diff n = ", nk("Adipo diff"),
  "  auc_mean = ", round(mean(md$score_aucell[md$L2 == "Adipo diff"]), 4))
A("")

## ---- 6A Core: Score vs Axis Gene Expression (Within Tumor Pool, Spearman + Detection Rate) ----
A("===============================================================================")
A("-- 6A Core: Intratumoral Scoring AUCell vs Axis Gene Expression --")
A("===============================================================================")
res <- list()
for (k in c("tumor_all", "tumor_noAd", "tumor_prog", "adipo_diff")) {
  i <- pools[[k]]
  if (length(i) < 50) { A(sprintf("[%s] is too small (%d), skip", k, length(i))); next }
  A(sprintf("---- pool = %s (n = %d) ----", k, length(i)))
  A(sprintf("  %-9s %9s %10s %11s %10s %10s", "gene", "detect%", "rho_aucell", "P", "rho_ams", "mean_expr"))
  for (g in G) {
    v <- expr[i, g]
    r1 <- suppressWarnings(cor(md$score_aucell[i], v, method = "spearman"))
    p1 <- suppressWarnings(cor.test(md$score_aucell[i], v, method = "spearman")$p.value)
    r2 <- suppressWarnings(cor(md$score_ams[i], v, method = "spearman"))
    res[[length(res) + 1]] <- data.frame(pool = k, gene = g, n = length(i),
                                         detect_pct = 100 * mean(v > 0),
                                         rho_aucell = r1, p_aucell = p1, rho_ams = r2,
                                         mean_expr = mean(v))
    A(sprintf("  %-9s %9.2f %10.4f %11.2e %10.4f %10.3f", g, 100 * mean(v > 0), r1, p1, r2, mean(v)))
  }
  A("")
}
RES <- do.call(rbind, res)
write.csv(RES, file.path(W, "s33_6a_corr.csv"), row.names = FALSE)
A("Write out s33_6a_corr.csv (", nrow(RES), " rows)")
A("")

## ---- Co-localization: High score ∩ RICTOR high ∩ CD36 high ----
A("===============================================================================")
A("-- Co-localization: the intersection of high score & high RICTOR & high CD36 in tumor cells (upper quartile of the whole pool for each) --")
A("===============================================================================")
for (k in c("tumor_all", "tumor_noAd")) {
  i <- pools[[k]]
  qs <- quantile(md$score_aucell[i], .75); qr <- quantile(expr[i, "RICTOR"], .75); qc <- quantile(expr[i, "CD36"], .75)
  hiS <- md$score_aucell[i] >= qs; hiR <- expr[i, "RICTOR"] >= qr; hiC <- expr[i, "CD36"] >= qc
  A(sprintf("---- pool = %s (n = %d) ----", k, length(i)))
  A(sprintf("HIGH SCORE: %6d (%.1f%%) | RICTOR HIGH: %6d (%.1f%%) | CD36 HIGH: %6d (%.1f%%)",
            sum(hiS), 100 * mean(hiS), sum(hiR), 100 * mean(hiR), sum(hiC), 100 * mean(hiC)))
  A(sprintf("  high score ∩ high RICTOR: %6d (%.1f%%)   observed/expected = %.2f", sum(hiS & hiR), 100 * mean(hiS & hiR),
            (mean(hiS & hiR)) / (mean(hiS) * mean(hiR))))
  A(sprintf("  high score ∩ high CD36: %6d (%.1f%%)   observed/expected = %.2f", sum(hiS & hiC), 100 * mean(hiS & hiC),
            (mean(hiS & hiC)) / (mean(hiS) * mean(hiC))))
  A(sprintf("  all three: %6d (%.1f%%)   observed/expected = %.2f", sum(hiS & hiR & hiC), 100 * mean(hiS & hiR & hiC),
            (mean(hiS & hiR & hiC)) / (mean(hiS) * mean(hiR) * mean(hiC))))
  # Fisher's test for enrichment of high score vs high RICTOR
  ft <- fisher.test(table(hiS, hiR))
  A(sprintf("Fisher (high score x high RICTOR): OR = %.3f P = %.3g", ft$estimate, ft$p.value))
  ft2 <- fisher.test(table(hiS, hiC))
  A(sprintf("Fisher (high score x high CD36): OR = %.3f P = %.3g", ft2$estimate, ft2$p.value))
  A("")
}

## ---- A-PPARG sensitivity analysis: Exclude PPARG and recalculate the score, and recalculate the correlation with RICTOR/CD36 ----
A("===============================================================================")
A("-- Q3 dual-track: score A−PPARG (z mean of 5 genes after excluding PPARG) --")
A("===============================================================================")
G5 <- c("SREBF1", "SCD", "HMGCR", "ACLY", "FASN")
G5 <- intersect(G5, rownames(obj))
m5 <- as.matrix(GetAssayData(obj, assay = "RNA", layer = "data")[G5, , drop = FALSE])
z <- t(scale(t(m5)))   # ★ Gene-by-gene (cross-cell) z-score, in the same direction as mean(z-score(log2CPM)) of D18
score_noPP <- colMeans(z, na.rm = TRUE)
i <- pools$tumor_all
for (g in c("RICTOR", "CD36", "PPARG")) {
  if (!g %in% colnames(expr)) next
  r <- suppressWarnings(cor(score_noPP[i], expr[i, g], method = "spearman"))
  p <- suppressWarnings(cor.test(score_noPP[i], expr[i, g], method = "spearman")$p.value)
  r0 <- suppressWarnings(cor(md$score_aucell[i], expr[i, g], method = "spearman"))
  A(sprintf("  tumor_all: A-PPARG vs %-7s rho = %+.4f (P=%.2e)   |   A(AUCell) vs %-7s rho = %+.4f",
            g, r, p, g, r0))
}
A("")
A("Note: AUCell is different from the z-mean convention. What is compared here is whether the direction and significance are consistent, not numerical comparability.")
A("")

## ----Export cell-level subtables (for graph join)----
out <- data.frame(
  barcode = rownames(md), patient = md$patient, tissue = md$tissue, L1 = md$L1, L2 = md$L2,
  bucket = md$bucket, score_aucell = md$score_aucell, score_ams = md$score_ams,
  RICTOR = expr[, "RICTOR"], CD36 = expr[, "CD36"],
  PPARG = if ("PPARG" %in% colnames(expr)) expr[, "PPARG"] else NA_real_,
  MTOR = if ("MTOR" %in% colnames(expr)) expr[, "MTOR"] else NA_real_,
  stringsAsFactors = FALSE
)
write.csv(out, gzfile(file.path(W, "s33_6a_cells.csv.gz")), row.names = FALSE)
A("Write out s33_6a_cells.csv.gz (", nrow(out), "cell)")
A("")
A("DONE_S33_6A")
