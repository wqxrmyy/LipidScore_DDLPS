## =============================================================================
## S33 · 6A-supplement (pseudobulk to dropout) + 6B pre-export
##  ---------------------------------------------------------------------------
## Motivation: 6A cell-level results expose tension - single cell dropout (RICTOR detection 20.4%, CD36 13.5%)
## Single-gene colocalization is invalidated (rho≈0.04/0.0015), while bulk layer r=0.55 is robust.
## non-reducing solution = pseudobulk aggregation (Project Step 6 has been implemented), and correct the co-localization convention.
## Also export: fig6_data/expr_tumor.rds + cell_meta_tumor.csv (for 6B), with A−PPARG score
## Output: _work/s33_6a2_report.txt / s33_6a2_pseudobulk.csv / s33_6a2_detect.csv
## =============================================================================
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })

W <- file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work")
D <- file.path(W, "p5_figures/fig6_data"); dir.create(D, showWarnings = FALSE)
LOG <- file.path(W, "s33_6a2_report.txt"); if (file.exists(LOG)) file.remove(LOG)
A <- function(...) { s <- paste0(...); cat(s, "\n", sep = ""); cat(s, "\n", sep = "", file = LOG, append = TRUE) }

A("===============================================================================")
A("S33 6A-complement pseudobulk to dropout + 6B pre-export", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
A("===============================================================================")

t0 <- Sys.time()
obj <- readRDS(file.path(W, "s39_seurat.s6.rds"))
A("Load s6.rds:", paste(dim(obj), collapse = " x "), "  ",
  round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), " s")
md <- obj[[]]

G <- c("RICTOR", "MTOR", "CD36", "PPARG", "FABP4", "ADIPOQ", "PLIN1",
       "SREBF1", "SCD", "HMGCR", "ACLY", "FASN", "MRC1", "ARG1", "IL10")
G <- intersect(G, rownames(obj))
A("Gene:", paste(G, collapse = ", "))
A("")

## ---------- A−PPARG sensitivity analysis score (Q3) ----------
G5 <- intersect(c("SREBF1", "SCD", "HMGCR", "ACLY", "FASN"), rownames(obj))
m5 <- as.matrix(GetAssayData(obj, assay = "RNA", layer = "data")[G5, , drop = FALSE])
## ★ Gene-by-gene (cross-cell) z-score: scale() defaults to column, and must be transposed → in the same direction as mean(z-score(log2CPM)) of D18
z5 <- t(scale(t(m5)))
md$score_noPPARG <- as.numeric(colMeans(z5, na.rm = TRUE))
A("A−PPARG score (5-gene z-mean): mean=", round(mean(md$score_noPPARG), 4),
  "  sd=", round(sd(md$score_noPPARG), 4))
A("Score Spearman with AUCell:",
  round(suppressWarnings(cor(md$score_noPPARG, md$score_aucell, method = "spearman")), 4))
rm(z5); gc(verbose = FALSE)

## ---------- Tumor cell subset ----------
sel <- which(md$L1 == "Tumor cells")
A("Tumor cells:", length(sel))
md$sample <- paste(md$patient, md$tissue, sep = "_")

X <- GetAssayData(obj, assay = "RNA", layer = "data")[G, sel, drop = FALSE]
A("Export matrix:", nrow(X), "gene x", ncol(X), "cell")

## ---------- pseudobulk: sample level / sample xL2 ----------
A("")
A("===============================================================================")
A("-- pseudobulk: sample level vs. sample xL2 level (score vs axis gene) --")
A("===============================================================================")
expr_sel <- as.matrix(t(GetAssayData(obj, assay = "RNA", layer = "data")[G, sel, drop = FALSE]))
mt <- md[sel, ]

pb <- function(keyvec, tag) {
  key <- factor(keyvec)
  n <- as.vector(table(key))
  sm <- rowsum(mt$score_aucell, group = key, reorder = TRUE)[, 1] / n
  sp <- rowsum(mt$score_noPPARG, group = key, reorder = TRUE)[, 1] / n
  ge <- rowsum(expr_sel, group = key, reorder = TRUE)
  df <- data.frame(key = rownames(ge), n_cells = n, score_aucell = sm, score_noPPARG = sp,
                   stringsAsFactors = FALSE)
  for (g in G) df[[g]] <- ge[, g] / n
  # Detection rate (proportion of cells with expression >0 in this key)
  for (g in G) {
    pos <- tapply(expr_sel[, g] > 0, key, mean)
    df[[paste0("det_", g)]] <- as.numeric(pos)
  }
  df
}

pb_s <- pb(mt$sample, "sample")
A(sprintf("[Sample level] %d samples (patient x tissue)", nrow(pb_s)))
pb_l2 <- pb(paste(mt$sample, mt$L2, sep = "|"), "samplexL2")
A(sprintf("[Sample xL2] %d rows", nrow(pb_l2)))
A("")

A("-- ★ Sample-level pseudobulk correlation (n =", nrow(pb_s), "sample)--")
A(sprintf("  %-9s %10s %11s %10s %11s %10s", "gene", "rho_aucell", "P", "rho_noPPARG", "P", "detect%"))
for (g in G) {
  r1 <- suppressWarnings(cor(pb_s$score_aucell, pb_s[[g]], method = "spearman"))
  p1 <- suppressWarnings(cor.test(pb_s$score_aucell, pb_s[[g]], method = "spearman")$p.value)
  r2 <- suppressWarnings(cor(pb_s$score_noPPARG, pb_s[[g]], method = "spearman"))
  p2 <- suppressWarnings(cor.test(pb_s$score_noPPARG, pb_s[[g]], method = "spearman")$p.value)
  A(sprintf("  %-9s %10.4f %11.2e %10.4f %11.2e %10.1f", g, r1, p1, r2, p2, 100 * mean(pb_s[[paste0("det_", g)]])))
}
A("")
A("-- ★ Sample xL2 pseudobulk correlation (n =", nrow(pb_l2), " rows) --")
A(sprintf("  %-9s %10s %11s %10s %11s", "gene", "rho_aucell", "P", "rho_noPPARG", "P"))
for (g in G) {
  r1 <- suppressWarnings(cor(pb_l2$score_aucell, pb_l2[[g]], method = "spearman"))
  p1 <- suppressWarnings(cor.test(pb_l2$score_aucell, pb_l2[[g]], method = "spearman")$p.value)
  r2 <- suppressWarnings(cor(pb_l2$score_noPPARG, pb_l2[[g]], method = "spearman"))
  p2 <- suppressWarnings(cor.test(pb_l2$score_noPPARG, pb_l2[[g]], method = "spearman")$p.value)
  A(sprintf("  %-9s %10.4f %11.2e %10.4f %11.2e", g, r1, p1, r2, p2))
}
A("")
A("★ Note: pseudobulk makes each point the 'mean expression of tumor cells in the sample' to avoid single cell dropout;")
A("It is at a different level than the bulk (TCGA n=50, r=0.55) convention and must be stated clearly when interpreting.")
A("")

write.csv(pb_s,  file.path(W, "s33_6a2_pseudobulk_sample.csv"), row.names = FALSE)
write.csv(pb_l2, file.path(W, "s33_6a2_pseudobulk_samplexL2.csv"), row.names = FALSE)
A("Writing s33_6a2_pseudobulk_sample.csv / _samplexL2.csv")
A("")

## ---------- Modified version of colocalization: stratified only in detected cells ----------
A("===============================================================================")
A("-- Revised version of co-localization (the previous version was invalid due to 75th percentile = 0): only make four grids within 'detected cells' --")
A("===============================================================================")
det_tab <- list()
for (g in c("RICTOR", "CD36")) {
  v <- expr_sel[, g]
  pos <- v > 0
  A(sprintf("---- %s ----", g))
  A(sprintf("  detected cells %d / %d (%.2f%%)", sum(pos), length(pos), 100 * mean(pos)))
  if (sum(pos) < 200) { A("Too small, skip"); next }
  sv <- mt$score_aucell
  q <- quantile(sv[pos], .75)
  hiS <- sv[pos] >= q
  qg <- quantile(v[pos], .75)
  hiG <- v[pos] >= qg
  A(sprintf("Detected in cells: high score %d (%.1f%%) | %s high %d (%.1f%%)",
            sum(hiS), 100 * mean(hiS), g, sum(hiG), 100 * mean(hiG)))
  A(sprintf("  intersection %d (%.1f%%) observed/expected = %.3f", sum(hiS & hiG), 100 * mean(hiS & hiG),
            mean(hiS & hiG) / (mean(hiS) * mean(hiG))))
  ft <- fisher.test(table(hiS, hiG))
  A(sprintf("  Fisher OR = %.3f  P = %.3g", ft$estimate, ft$p.value))
  det_tab[[g]] <- data.frame(gene = g, n_detect = sum(pos), pct_detect = 100 * mean(pos),
                             n_intersect = sum(hiS & hiG), obs_exp = mean(hiS & hiG) / (mean(hiS) * mean(hiG)),
                             OR = as.numeric(ft$estimate), P = ft$p.value)
  # Scoring tertiles vs. detection rate (dose relationship) - use rank division to avoid parallel values that make breaks not unique
  rk <- rank(sv, ties.method = "first")
  tt <- cut(rk, breaks = c(0, length(sv) / 3, 2 * length(sv) / 3, length(sv)),
            labels = c("low", "mid", "high"), include.lowest = TRUE)
  dr <- tapply(pos, tt, mean)
  A("Detection rate under scoring tertiles:", paste(sprintf("%s=%.1f%%", names(dr), 100 * dr), collapse = "  "))
  A("")
}
if (length(det_tab)) write.csv(do.call(rbind, det_tab), file.path(W, "s33_6a2_detect.csv"), row.names = FALSE)

## ---------- Export 6B Input ----------
A("===============================================================================")
A("-- Export 6B input --")
A("===============================================================================")
saveRDS(X, file.path(D, "expr_tumor.rds"))
cm <- data.frame(barcode = colnames(X), patient = mt$patient, tissue = mt$tissue,
                 sample = mt$sample, L1 = mt$L1, L2 = mt$L2, L3 = mt$L3,
                 score_aucell = mt$score_aucell, score_ams = mt$score_ams,
                 score_noPPARG = mt$score_noPPARG, bucket = mt$bucket,
                 stringsAsFactors = FALSE)
write.csv(cm, file.path(D, "cell_meta_tumor.csv"), row.names = FALSE, fileEncoding = "UTF-8-BOM")
A("expr_tumor.rds: ", nrow(X), "gene x", ncol(X), "cells (log1p CP10K, sparse)")
A("cell_meta_tumor.csv: ", nrow(cm), "Row (contains score_noPPARG)")
A("")

## ---------- Score distribution check (for figure legend) ----------
A("-- Score distribution check (for 6A legend) --")
A(sprintf("AUCell in tumor cells: mean=%.4f Median=%.4f P90=%.4f", mean(mt$score_aucell),
          median(mt$score_aucell), quantile(mt$score_aucell, .9)))
A(sprintf("A−PPARG in tumor cells: mean=%.4f Median=%.4f", mean(mt$score_noPPARG), median(mt$score_noPPARG)))
ntum <- length(sel); nall <- ncol(obj)
A(sprintf("  tumor cells as share of all cells: %d / %d = %.1f%%", ntum, nall, 100 * ntum / nall))
A("")
A("DONE_S33_6A2")
