## =============================================================================
## S33 · Fig6 6D: Expression of mTORC2/PPAR-γ/CD36 in TAM subpopulation + neighborhood enrichment with high-scoring tumor cells
##  ---------------------------------------------------------------------------
##  Q7/Q13 convention: this project has **no spatial transcriptomics** -> always call it "UMAP neighbourhood enrichment", and **avoid the word spatial in the text**
## Q5 convention (non-reducing): Main convention = L2 Macrophages (TAM1+TAM3); sensitivity analysis = + single core (Monocytes)
## Input: s39_seurat.s6.rds
## Output: _work/s33_6d_*.csv / s33_6d_report.txt
## =============================================================================
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })

W <- file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work")
LOG <- file.path(W, "s33_6d_report.txt"); if (file.exists(LOG)) file.remove(LOG)
A <- function(...) { s <- paste0(...); cat(s, "\n", sep = ""); cat(s, "\n", sep = "", file = LOG, append = TRUE) }

A("===============================================================================")
A("S33 6D TAM subpopulation expression + UMAP neighborhood enrichment", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
A("===============================================================================")

obj <- readRDS(file.path(W, "s39_seurat.s6.rds"))
md <- obj[[]]
A("Loading:", paste(dim(obj), collapse = " x "))
A("")

## ---------- (1) Myeloid system composition (Q5 convention evidence) ----------
A("-- [1] Composition of myeloid system --")
mye <- md[md$L1 == "Myeloid cells", ]
tb <- table(mye$L2); tb3 <- table(mye$L3)
for (k in names(sort(tb, decreasing = TRUE))) A(sprintf("  L2 %-16s %7d", k, tb[k]))
A("---- L3 (within Macrophages) ----")
mac3 <- table(md$L3[md$L2 == "Macrophages"])
for (k in names(sort(mac3, decreasing = TRUE))) A(sprintf("  L3 %-16s %7d", k, mac3[k]))
A("")

## ---------- (2) Axis gene expression in macrophage subpopulation ----------
G <- intersect(c("RICTOR", "MTOR", "CD36", "PPARG", "FABP4",
                 "MRC1", "ARG1", "IL10", "TGFB1", "CD163", "SPP1", "APOE", "TREM2", "LYZ"), rownames(obj))
E <- as.matrix(t(GetAssayData(obj, assay = "RNA", layer = "data")[G, , drop = FALSE]))

A("-- [2] Macrophage subpopulation axis gene expression (main convention L2 = Macrophages) --")
mac <- which(md$L2 == "Macrophages")
A(sprintf("Macrophage n = %d (L3: %s)", length(mac),
          paste(sprintf("%s=%d", names(mac3), as.integer(mac3)), collapse = ", ")))
A(sprintf("  %-8s %10s %10s %10s %10s %10s", "gene", "detect%", "mean", "TAM1_det", "TAM3_det", "tumor_mean"))
tum <- which(md$L1 == "Tumor cells")
rows <- list()
for (g in G) {
  d_all <- 100 * mean(E[mac, g] > 0)
  m_all <- mean(E[mac, g])
  d1 <- if (any(md$L3[mac] == "TAM1")) 100 * mean(E[mac[md$L3[mac] == "TAM1"], g] > 0) else NA
  d3 <- if (any(md$L3[mac] == "TAM3")) 100 * mean(E[mac[md$L3[mac] == "TAM3"], g] > 0) else NA
  mt <- mean(E[tum, g])
  A(sprintf("  %-8s %10.2f %10.3f %10.2f %10.2f %10.3f", g, d_all, m_all, d1, d3, mt))
  rows[[length(rows) + 1]] <- data.frame(gene = g, det_mac = d_all, mean_mac = m_all,
                                         det_TAM1 = d1, det_TAM3 = d3, mean_tumor = mt)
}
write.csv(do.call(rbind, rows), file.path(W, "s33_6d_mac_genes.csv"), row.names = FALSE)
A("")

## ---------- (3) Detection rate of axis genes in macrophages vs whole cell background ----------
A("-- [3] Axis gene detection rate: macrophages vs all (determining whether macrophages are specific) --")
A(sprintf("  %-8s %10s %10s %8s", "gene", "mac%", "all%", "multiple"))
for (g in c("RICTOR", "MTOR", "CD36", "PPARG", "MRC1", "ARG1", "IL10")) {
  dm <- 100 * mean(E[mac, g] > 0); da <- 100 * mean(E[, g] > 0)
  A(sprintf("  %-8s %10.2f %10.2f %8.2f", g, dm, da, dm / max(da, 1e-9)))
}
A("")

## ---------- (4) M2-like marker scoring (Q11: cannot be called M2 subgroup) ----------
A("-- [4] M2-like marker score (MRC1/ARG1/IL10; Q11: used only as an 'M2-like marker score') --")
m2g <- intersect(c("MRC1", "ARG1", "IL10"), rownames(obj))
mm <- as.matrix(GetAssayData(obj, assay = "RNA", layer = "data")[m2g, , drop = FALSE])
z <- t(scale(t(mm)))                       # Gene by gene and across cells z
m2s <- colMeans(z, na.rm = TRUE)
A(sprintf("Scoring: Macrophagy mean=%.4f median=%.4f | overall mean=%.4f", mean(m2s[mac]), median(m2s[mac]), mean(m2s)))
A(sprintf("  TAM1 mean=%.4f | TAM3 mean=%.4f",
          mean(m2s[mac[md$L3[mac] == "TAM1"]]), mean(m2s[mac[md$L3[mac] == "TAM3"]])))
wt <- suppressWarnings(wilcox.test(m2s[mac][md$L3[mac] == "TAM1"], m2s[mac][md$L3[mac] == "TAM3"]))
A(sprintf("  TAM1 vs TAM3 Wilcoxon P = %.4g", wt$p.value))
A("")

## ---------- (5) UMAP neighborhood enrichment (spatial wording prohibited) ----------
A("===============================================================================")
A("-- [5] UMAP Neighborhood Enrichment: Proportion of macrophages in k-nearest neighbors of high-scoring tumor cells vs expectation --")
A("===============================================================================")
coord <- as.matrix(md[, c("umap1", "umap2")])
qS <- quantile(md$score_aucell[tum], .75)
hiT <- tum[md$score_aucell[tum] >= qS]
loT <- tum[md$score_aucell[tum] <  qS]
A(sprintf("Tumor cells: high score %d, low score %d (quartile cutoff %.4f)", length(hiT), length(loT), qS))

knn_prop <- function(idx, cand, k = 30) {
  ## Computes the k nearest neighbors of idx within the candidate pool cand, returning the mean of the proportion of macrophages in the neighbors
  cds <- coord[cand, , drop = FALSE]
  org <- coord[idx, , drop = FALSE]
  out <- numeric(nrow(org))
  step <- 2000
  mac_of_cand <- md$L2[cand] == "Macrophages"
  for (s in seq(1, nrow(org), by = step)) {
    e <- min(s + step - 1, nrow(org))
    blk <- org[s:e, , drop = FALSE]
    ## Distance (blocking, avoid huge matrices)
    d <- outer(blk[, 1], cds[, 1], "-")^2 + outer(blk[, 2], cds[, 2], "-")^2
    for (i in seq_len(nrow(blk))) {
      o <- order(d[i, ])[seq_len(k + 1)]        # The first is usually self
      o <- setdiff(o, s + i - 1)[seq_len(k)]
      out[s + i - 1] <- mean(mac_of_cand[o])
    }
  }
  out
}

## Use a sample pool of "same patient and same tissue" as a control (to control for patient/tissue confounding)
A("Neighborhood uses 'same patient and same tissue' cell pool (to control the mixing of patients and tissues)")
res <- list()
run <- function(idx, tag) {
  if (length(idx) < 20) { A(sprintf("[%s] is too small", tag)); return(NULL) }
  ## Patient-by-tissue stratification
  key <- paste(md$patient, md$tissue, sep = "_")
  props <- pct_exp <- NULL
  allp <- numeric(0); allexp <- numeric(0)
  for (k in unique(key[idx])) {
    ii <- idx[key[idx] == k]
    if (length(ii) < 5) next
    cand <- which(key == k)
    ## Sampling upper limit to control the amount of calculation (up to 400 queries per layer)
    if (length(ii) > 400) ii <- sample(ii, 400)
    p <- knn_prop(ii, cand, k = 30)
    exp_mac <- mean(md$L2[cand] == "Macrophages")
    allp <- c(allp, p); allexp <- c(allexp, rep(exp_mac, length(p)))
  }
  if (!length(allp)) { A(sprintf("[%s] No valid layer", tag)); return(NULL) }
  obs <- mean(allp); exp0 <- mean(allexp)
  tt <- suppressWarnings(t.test(allp, mu = exp0))
  A(sprintf("[%s] n_query=%d Proportion of macrophages among neighbors Observation=%.4f Expectation (proportion in pool)=%.4f Enrichment multiple=%.2f t test P=%.3g",
            tag, length(allp), obs, exp0, obs / exp0, tt$p.value))
  list(tag = tag, n = length(allp), observed = obs, expected = exp0, fold = obs / exp0, p = tt$p.value)
}

A("")
r1 <- run(hiT, "high_score_tumor")
r2 <- run(loT, "low_score_tumor")
A("")
if (!is.null(r1) && !is.null(r2)) {
  A(sprintf("★ High vs low score tumor cells: neighbor macrophage ratio difference = %+.4f (%.2f× vs %.2f×)",
            r1$observed - r2$observed, r1$fold, r2$fold))
}
write.csv(do.call(rbind, lapply(list(r1, r2), function(z) if (!is.null(z)) as.data.frame(z))),
          file.path(W, "s33_6d_neighborhood.csv"), row.names = FALSE)
A("")
A("★ Wording discipline: This section is neighborhood enrichment on UMAP two-dimensional embedding, **not spatial adjacency**;")
A("  The manuscript must not use spatial / spatially adjacent wording (Q7/Q13).")
A("")
A("DONE_S33_6D")
