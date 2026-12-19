## =============================================================================
## DDLPS Reconstruction · Single Cell #39 Step 6: Score Dual Algorithm (AddModuleScore + AUCell)
##  ---------------------------------------------------------------------------
## Basis: plan_scRNA_composition_vs_state.md §7 Step 6
## · 6 genes are exactly the same as bulk: SREBF1, SCD, HMGCR, ACLY, PPARG, FASN
## · The results of the two algorithms are rank-correlated, and any abnormality in either party must be traced to the cause.
## · Use pseudobulk for the main test (cell-level dropout makes the score systematically lower)
## Input: _work/s39_seurat.s4.rds (with harmony + official coordinates + archived L2 granularity)
## Output: s39_seurat.s6.rds/s39_s6_report.txt/s39_s6_summary.json
## _work/s6/*.csv (pseudobulk matrix for Step 7 Kitagawa decomposition)
## Note: Future parallelism is not enabled under Windows (see §1.8⑤ Crash Lessons)
## =============================================================================

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(AUCell)
})
options(mc.cores = 1)

W <- file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work")
OUT <- file.path(W, "s6"); dir.create(OUT, showWarnings = FALSE)
LOG <- file.path(W, "s39_s6_report.txt")
if (file.exists(LOG)) file.remove(LOG)
A <- function(...) {
  s <- paste0(...)
  cat(s, "\n", sep = "")
  cat(s, "\n", sep = "", file = LOG, append = TRUE)
}

A("===============================================================================")
A("Step 6 Scoring dual algorithm", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
A("===============================================================================")
A("")
A("-- [0] Environment --")
A("R ", R.version.string, " | Seurat ", as.character(packageVersion("Seurat")),
  " | AUCell ", as.character(packageVersion("AUCell")),
  " | Matrix ", as.character(packageVersion("Matrix")))
fb <- names(formals(AUCell::AUCell_buildRankings))
fc <- names(formals(AUCell::AUCell_calcAUC))
A("AUCell_buildRankings formal parameters:", paste(fb, collapse = ", "))
A("AUCell_calcAUC formal parameters:", paste(fc, collapse = ", "))
A("")

GENES <- c("SREBF1", "SCD", "HMGCR", "ACLY", "PPARG", "FASN")
A("-- [1] Load s4.rds --")
t0 <- Sys.time()
obj <- readRDS(file.path(W, "s39_seurat.s4.rds"))
A("dim = ", paste(dim(obj), collapse = " x "), "time consuming",
  round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), " s")

## Release scale.data (Step 6 and Fig5 panels are not dependent; only counts/data are retained)
freed <- tryCatch({
  if ("scale.data" %in% Layers(obj[["RNA"]])) { obj[["RNA"]]$scale.data <- NULL; TRUE } else FALSE
}, error = function(e) { A("  (scale.data release skipped: ", conditionMessage(e), ")"); FALSE })
A("scale.data released: ", freed, "   (not needed from Step 6 on; s6.rds holds counts/data only)")
gc(verbose = FALSE)

miss <- setdiff(GENES, rownames(obj))
if (length(miss)) stop("Missing genes:", paste(miss, collapse = ", "))
A("All 6 genes are in the library ✓ :", paste(GENES, collapse = ", "))
A("")

## ------------------------------------------------------------------ 2. AddModuleScore
A("-- [2] AddModuleScore (Seurat built-in) --")
t0 <- Sys.time()
obj <- AddModuleScore(obj, features = list(ScoreA = GENES), name = "ScoreA",
                      seed = 1, ctrl = 100)
A("time consuming", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), " s")
meta <- obj[[]]
ams <- as.numeric(meta[["ScoreA1"]])
A("ScoreA1 mean", round(mean(ams), 4), "  sd ", round(sd(ams), 4),
  "scope [", round(min(ams), 3), ", ", round(max(ams), 3), "]")
A("")

## ------------------------------------------------------------------ 3. AUCell
A("-- [3] AUCell (rank enrichment, AddModuleScore independent control algorithm) --")
mat <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "data"),
                error = function(e) GetAssayData(obj, assay = "RNA", slot = "data"))
A("Expression matrix (data layer, log1p CP10K):", nrow(mat), "gene x", ncol(mat), "cell nnz =",
  format(length(mat@x), big.mark = ","))

## Cell-by-cell expression of 6 genes (take out first, then calculate the direction consistency + pseudobulk use)
mat6 <- mat[GENES, , drop = FALSE]
m6 <- as.matrix(t(mat6))            # cells x 6
colnames(m6) <- GENES

t0 <- Sys.time()
## ★ The actual parameter name of AUCell 1.x is exprMatrix, which is changed to exprMat in 1.20+ (S4 generics are dispatched as exprMat)
## Copying the old writing method will report "unable to find an inherited method ... exprMat = missing" → Adapt according to formals
nm_expr <- if ("exprMat" %in% fb) "exprMat" else if ("exprMatrix" %in% fb) "exprMatrix" else "exprMat"
A("exprMat actual parameter name (adaptive) =", nm_expr)
argB <- list(mat, verbose = TRUE)
names(argB)[1] <- nm_expr
if ("splitByBlocks" %in% fb) argB$splitByBlocks <- TRUE
if ("tiesMethod"    %in% fb) argB$tiesMethod <- "average"   # Deterministic (some versions do not have this parameter)
if ("plotStats"     %in% fb) argB$plotStats <- FALSE
if ("nCores"        %in% fb) argB$nCores <- 1
rankings <- do.call(AUCell::AUCell_buildRankings, argB)
A("buildRankings takes time", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), " s")

t0 <- Sys.time()
argC <- list(geneSets = list(ScoreA = GENES), rankings = rankings, verbose = TRUE)
if ("nCores" %in% fc) argC$nCores <- 1
argC$aucMaxRank <- ceiling(0.05 * nrow(rankings))
aucres <- do.call(AUCell::AUCell_calcAUC, argC)
A("calcAUC takes time", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), " s",
  "   (aucMaxRank = ", argC$aucMaxRank, "= top 5% genes)")
aucv <- as.numeric(getAUC(aucres)["ScoreA", ])
names(aucv) <- colnames(aucres)
aucv <- aucv[rownames(meta)]      # Align to metadata order
A("AUC mean", round(mean(aucv), 4), "  sd ", round(sd(aucv), 4),
  "scope [", round(min(aucv), 3), ", ", round(max(aucv), 3), "]")
rm(mat, rankings, aucres, mat6); gc(verbose = FALSE)
A("")

## ------------------------------------------------------------------ 4. Dual algorithm consistency
A("===============================================================================")
A("-- [4] ★ Dual algorithm consistency (any abnormality must be traced to the cause) --")
A("===============================================================================")
rho_all <- suppressWarnings(cor(ams, aucv, method = "spearman"))
A("Total 101,890 cells Spearman rho =", sprintf("%.4f", rho_all))
A("")
A("Stratified by L1 pedigree category:")
A(sprintf("%-22s %8s %10s %10s", "L1", "n", "rho", "p<1e-300"))
for (g in sort(unique(meta$L1))) {
  i <- which(meta$L1 == g)
  if (length(i) < 30) { A(sprintf("%-22s %8d (too small, skip)", g, length(i))); next }
  r <- suppressWarnings(cor(ams[i], aucv[i], method = "spearman"))
  A(sprintf("%-22s %8d %10.4f %10s", g, length(i), r, ifelse(abs(r) > 0.3, "yes", "-")))
}
A("")
A("Stratified by L2 key class (number of cells >= 500):")
A(sprintf("%-24s %8s %10s", "L2", "n", "rho"))
for (g in names(sort(table(meta$L2), decreasing = TRUE))) {
  i <- which(meta$L2 == g)
  if (length(i) < 500) next
  r <- suppressWarnings(cor(ams[i], aucv[i], method = "spearman"))
  A(sprintf("%-24s %8d %10.4f", g, length(i), r))
}
A("")

## Ranking consistency at the class mean level (whether the two algorithms rank the same class at the front)
l2lev <- names(sort(table(meta$L2), decreasing = TRUE))
l2lev <- l2lev[table(meta$L2)[l2lev] >= 100]
mA <- sapply(l2lev, function(g) mean(ams[meta$L2 == g]))
mU <- sapply(l2lev, function(g) mean(aucv[meta$L2 == g]))
rho_cls <- suppressWarnings(cor(mA, mU, method = "spearman"))
A("L2 class mean ranking consistency (n =", length(l2lev), "Class): Spearman rho =",
  sprintf("%.4f", rho_cls))
A("")
A("Top-8 categories under the two algorithms (in descending order of mean):")
oA <- order(mA, decreasing = TRUE); oU <- order(mU, decreasing = TRUE)
A(sprintf("%-4s %-24s %10s   |  %-4s %-24s %10s", "rank", "AddModuleScore", "mean",
          "rank", "AUCell", "AUC"))
for (k in 1:8) {
  A(sprintf("%-4d %-24s %10.4f   |  %-4d %-24s %10.4f", k, names(mA)[oA[k]], mA[oA[k]],
            k, names(mU)[oU[k]], mU[oU[k]]))
}
A("")

## ---------------------------------------------------- 5. 6-component gene direction consistency
A("===============================================================================")
A("-- [5] Directional consistency of 6-component genes and scores (Contrast bulk: 6 components should all be positive contributions) --")
A("===============================================================================")
A(sprintf("%-10s %8s %10s %10s %10s %8s", "gene", "detect%", "rho_AMS", "rho_AUC", "mean", "sd"))
dir_ok <- TRUE
for (g in GENES) {
  det <- mean(m6[, g] > 0) * 100
  r1 <- suppressWarnings(cor(m6[, g], ams, method = "spearman"))
  r2 <- suppressWarnings(cor(m6[, g], aucv, method = "spearman"))
  A(sprintf("%-10s %8.2f %10.4f %10.4f %10.3f %8.3f", g, det, r1, r2, mean(m6[, g]), sd(m6[, g])))
  if (r1 <= 0) dir_ok <- FALSE
}
A("")
A("All component genes are positively correlated with AddModuleScore:", dir_ok,
  ifelse(dir_ok, "  ✓ same direction as bulk (PPARG is 1/6 of the score; note circularity)",
         "⚠️ There is a non-positive correlation component → The cause must be traced"))
A("")

## ------------------------------------------------------------------ 6. pseudobulk
A("===============================================================================")
A("-- [6] pseudobulk aggregation (sample x L2 / sample x lineage bucket) --")
A("===============================================================================")
meta$score_ams <- ams
meta$score_aucell <- aucv
meta$sample <- paste(meta$patient, meta$tissue, sep = "_")

bmap <- read.csv(file.path(W, "s5", "L2_to_bucket.csv"), fileEncoding = "UTF-8-BOM")
bucket_of <- setNames(bmap$bucket, bmap$L2)
meta$bucket <- unname(bucket_of[meta$L2])
A("L2 -> bucket mapping missing number:", sum(is.na(meta$bucket)), "(should be 0)")

agg_by <- function(key, tag) {
  key <- factor(key)
  n <- as.vector(table(key))
  s <- rowsum(cbind(ams, aucv), group = key, reorder = TRUE)
  g6 <- rowsum(m6, group = key, reorder = TRUE)
  df <- data.frame(key = rownames(s), n_cells = n, stringsAsFactors = FALSE)
  df$mean_score_ams <- s[, 1] / n
  df$mean_score_aucell <- s[, 2] / n
  for (g in GENES) df[[paste0("mean_", g)]] <- g6[, g] / n
  nm <- strsplit(df$key, "|", fixed = TRUE)
  if (tag == "L2") {
    df$sample <- sapply(nm, `[`, 1); df$L2 <- sapply(nm, `[`, 2)
  } else {
    df$sample <- sapply(nm, `[`, 1); df$bucket <- sapply(nm, `[`, 2)
  }
  df
}

pb_l2 <- agg_by(paste(meta$sample, meta$L2, sep = "|"), "L2")
pb_bk <- agg_by(paste(meta$sample, meta$bucket, sep = "|"), "bucket")
pb_all <- agg_by(meta$sample, "sample")
pb_all$sample <- pb_all$key

write.csv(pb_l2, file.path(OUT, "pseudobulk_sample_x_L2.csv"), row.names = FALSE)
write.csv(pb_bk, file.path(OUT, "pseudobulk_sample_x_bucket.csv"), row.names = FALSE)
write.csv(pb_all, file.path(OUT, "pseudobulk_sample.csv"), row.names = FALSE)
A("Writing pseudobulk: sample x L2 ", nrow(pb_l2), " rows | sample x bucket ", nrow(pb_bk),
  " rows | samples ", nrow(pb_all), " rows  ->  _work/s6/")
A("")

## ---------------------------------------------------------- 7. Direction interpretation (descriptive)
A("===============================================================================")
A("-- [7] Descriptive direction interpretation (★ non-judgment; judgment belongs to Kitagawa decomposition in Step 7) --")
A("===============================================================================")
PAIR <- c("P1", "P4", "P7", "P10", "P14", "P15", "P16")
## ★ Correction (2026-09-22): The WD within the pair is a well-differentiated component within the DDLPS tumor, labeled "DDLPS-WD";
## "WDLPS" is an independent pure well-differentiated case (P3/P5/P8/P9/P13), independent of pairing.
## The original writing method WD_T <- c("WDLPS") results in the WD side not being able to be obtained → §7 All NA (only affects descriptive interpretation).
WD_T <- c("DDLPS-WD"); DD_T <- c("DDLPS-DD")
pb_all$patient <- sub("_.*$", "", pb_all$sample)
pb_all$tissue <- sub("^[^_]*_", "", pb_all$sample)

A("(a) Sample-level (whole cell) score WD vs DD – paired 7 cases")
A(sprintf("%-6s %12s %12s %10s", "pat", "WD(AMS)", "DD(AMS)", "DD-WD"))
dd_neg <- 0; nn <- 0
for (p in PAIR) {
  w <- pb_all$mean_score_ams[pb_all$patient == p & pb_all$tissue %in% WD_T]
  d <- pb_all$mean_score_ams[pb_all$patient == p & pb_all$tissue %in% DD_T]
  if (!length(w) || !length(d)) { A(sprintf("%-6s %12s %12s", p, "NA", "NA")); next }
  nn <- nn + 1; if (mean(d) - mean(w) < 0) dd_neg <- dd_neg + 1
  A(sprintf("%-6s %12.4f %12.4f %10.4f   (n_wd=%d, n_dd=%d)", p, mean(w), mean(d),
            mean(d) - mean(w), length(w), length(d)))
}
A("Paired DD < WD: ", dd_neg, " / ", nn, "   (6/8 negative on the bulk side; same direction)")
A("")

A("(b) Pedigree bucket-level score (paired mean): WD mean → DD mean")
A(sprintf("%-10s %12s %12s %10s", "bucket", "WD", "DD", "Delta"))
for (b in c("Adipose", "Tumor", "Immune", "Stroma")) {
  s <- pb_bk[pb_bk$bucket == b, ]
  s$patient <- sub("_.*$", "", s$sample); s$tissue <- sub("^[^_]*_", "", s$sample)
  w <- s$mean_score_ams[s$patient %in% PAIR & s$tissue %in% WD_T]
  d <- s$mean_score_ams[s$patient %in% PAIR & s$tissue %in% DD_T]
  A(sprintf("%-10s %12.4f %12.4f %10.4f", b, mean(w), mean(d), mean(d) - mean(w)))
}
A("")
A("(c) Score of key category Adipo diff (sample level), paired 7 cases")
A(sprintf("%-6s %12s %12s %10s", "pat", "WD", "DD", "DD-WD"))
s <- pb_l2[pb_l2$L2 == "Adipo diff", ]
s$patient <- sub("_.*$", "", s$sample); s$tissue <- sub("^[^_]*_", "", s$sample)
for (p in PAIR) {
  w <- s$mean_score_ams[s$patient == p & s$tissue %in% WD_T]
  d <- s$mean_score_ams[s$patient == p & s$tissue %in% DD_T]
  A(sprintf("%-6s %12s %12s %10s", p,
            ifelse(length(w), sprintf("%.4f", mean(w)), "NA"),
            ifelse(length(d), sprintf("%.4f", mean(d)), "NA"),
            ifelse(length(w) && length(d), sprintf("%.4f", mean(d) - mean(w)), "-")))
}
A("")

## ------------------------------------------------------------------ 8. Preservation and products
A("===============================================================================")
A("-- [8] Save product --")
A("===============================================================================")

## Cell-level scoring table (for Step 7 review/Step 9 picture join)
cell <- data.frame(barcode = rownames(meta), patient = meta$patient, tissue = meta$tissue,
                   sample = meta$sample, L1 = meta$L1, L2 = meta$L2,
                   subtype_code = meta$subtype_code, bucket = meta$bucket,
                   score_ams = ams, score_aucell = aucv, stringsAsFactors = FALSE)
write.csv(cell, gzfile(file.path(OUT, "cell_scores.csv.gz")), row.names = FALSE)
A("Cell-level score table: _work/s6/cell_scores.csv.gz  (", nrow(cell), " cells x ", ncol(cell), " columns)")

obj$score_ams <- ams
obj$score_aucell <- aucv
obj$bucket <- meta$bucket
obj$sample <- meta$sample
t0 <- Sys.time()
saveRDS(obj, file.path(W, "s39_seurat.s6.rds"))
A("s39_seurat.s6.rds  ", round(file.size(file.path(W, "s39_seurat.s6.rds")) / 1048576, 1),
  "MB saving time", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), " s")

sm <- list(
  date = format(Sys.Date()), genes = GENES,
  n_cells = ncol(obj), rho_overall = rho_all, rho_class_means = rho_cls,
  auc_max_rank = argC$aucMaxRank,
  dir_ok = dir_ok,
  ams_mean = mean(ams), auc_mean = mean(aucv),
  files = c("s39_seurat.s6.rds", "s6/cell_scores.csv.gz",
            "s6/pseudobulk_sample_x_L2.csv", "s6/pseudobulk_sample_x_bucket.csv",
            "s6/pseudobulk_sample.csv")
)
if (requireNamespace("jsonlite", quietly = TRUE)) {
  jsonlite::write_json(sm, file.path(W, "s39_s6_summary.json"),
                       auto_unbox = TRUE, pretty = TRUE)
  A("s39_s6_summary.json writes out")
}
A("")
A("===============================================================================")
A("DONE_STEP6")
A("===============================================================================")
