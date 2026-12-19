suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(harmony); library(future); library(FNN)
})
# ★ Step 3 Actual measurement: plan("multisession") on Windows will crash due to future globals exceeding the limit.
# And repeated serialization of 2 GB objects is 20 times slower. Entire single process.
plan("sequential")

W   <- file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work")
LOG <- file.path(W, "s39_s4_report.txt")
sink(LOG, split = TRUE)
say <- function(...) cat(sprintf(...), "\n")
t_start <- Sys.time()

say("== Step 4 Batch calibration (batch = patients, not samples) ==")
say("start: %s", format(t_start))
say("")
say("Design basis: sample = patient x tissue. harmony corrects the overall offset by patient;")
say("If correction were done by sample, the real biological difference between WD/DD of the same patient would be erased as well.")
say("Positioning of this step: Robustness verification + visual base map. The core verdict (Q2 Kitagawa decomposition) does not rely on embedding.")
say("Tool: FNN::get.knn(KD-tree), avoids unrolling n x n distance matrices.")

so <- readRDS(file.path(W, "s39_seurat.s3.rds"))
say("\nloaded: %d genes x %d cells", nrow(so), ncol(so))

# ================= [0] metadata check =================
say("\n-- [0] metadata check --")
say("cols:       %s", paste(colnames(so@meta.data), collapse = ", "))
say("assays:     %s", paste(names(so@assays), collapse = ", "))
say("reductions: %s", paste(names(so@reductions), collapse = ", "))
say("This step uses:  patient / tissue / L1 / L2 / L3")

gd <- so@meta.data[["grade"]]
if (!is.null(gd)) {
  uv <- sort(unique(as.character(gd)))
  say("\n※ note: the metadata grade column has %d distinct values, e.g. %s",
      length(uv), paste(utils::head(uv, 10), collapse = ", "))
  say("  these are not pathological grades 1/2/3 (the values map one-to-one to the number of L3 cell types, e.g. 11777 = Adipo diff_1);")
  say("It is suspected that the type code in the comment file is mistakenly named grade. This column is not used in this step;")
  say("The original barcodes column definition has been checked separately (see s39_s4_barcode_cols.txt).")
}

# ================= [1] Indicator function =================
DIMS <- 1:30
KK   <- 30   # kNN neighbor number

mix_stats <- function(emb, batch, l1, l3, tissue, k = KK) {
  nn <- FNN::get.knn(emb, k = k)$nn.index
  n  <- nrow(emb)
  f  <- function(v) {
    v <- as.character(v)
    mean(rowMeans(matrix(v[nn], nrow = n) == v))
  }
  c(same_patient = f(batch), same_L1 = f(l1), same_L3 = f(l3), same_tissue = f(tissue))
}
rand_base <- function(x) { p <- table(x) / length(x); sum(p^2) }

# Two-class kNN discrimination, return acc / majority class baseline / gain
classify_knn <- function(emb, lab, k = 15) {
  lab <- as.character(lab)
  if (length(unique(lab)) < 2) return(NULL)
  nn   <- FNN::get.knn(emb, k = k)$nn.index
  pred <- apply(matrix(lab[nn], nrow = nrow(emb)), 1,
                function(x) { tb <- table(x); names(tb)[which.max(tb)] })
  acc  <- mean(pred == lab)
  base <- max(prop.table(table(lab)))
  c(acc = acc, base = base, gain = acc - base,
    ngain = (acc - base) / max(1 - base, 1e-9), n = length(lab))
}

say("\n-- [1] Random baseline (from current cell composition) --")
say("Same patient %.4f | Same as L1 %.4f | Same as L3 %.4f | Same tissue %.4f",
    rand_base(so$patient), rand_base(so$L1), rand_base(so$L3), rand_base(so$tissue))

# ================= [2] Before correction =================
pca_emb <- Embeddings(so, "pca")[, DIMS]
say("\n-- [2] Before correction (PCA 1:30) kNN(%d) --", KK)
t0 <- Sys.time()
m0 <- mix_stats(pca_emb, so$patient, so$L1, so$L3, so$tissue)
say("Same patient %.4f | Same L1 %.4f | Same L3 %.4f | Same tissue %.4f [%.1fs]",
    m0["same_patient"], m0["same_L1"], m0["same_L3"], m0["same_tissue"],
    as.numeric(difftime(Sys.time(), t0, units = "secs")))

# ================= [3] harmony =================
say("\n-- [3] RunHarmony (group.by.vars = patient) --")
say("harmony %s; RunHarmony is an S3 generic, and the parameter name is measured using the candidate chain:",
    as.character(packageVersion("harmony")))
cands <- list(
  list(group.by.vars = "patient", reduction = "pca", dims.use = DIMS,
       reduction.save = "harmony", ncores = 8, verbose = FALSE),
  list(group.by.vars = "patient", reduction = "pca", dims.use = DIMS,
       reduction.save = "harmony", verbose = FALSE),
  list(group.by.vars = "patient", reduction = "pca", dims.use = DIMS,
       reduction.name = "harmony", verbose = FALSE),
  list(group.by.vars = "patient", reduction = "pca", dims.use = DIMS,
       reduction.name = "harmony"),
  list(group.by.vars = "patient", reduction = "pca", dims.use = DIMS),
  list(group.by.vars = "patient", reduction = "pca", dims = DIMS,
       reduction.name = "harmony"),
  list(group.by.vars = "patient", reduction = "pca")
)
t0 <- Sys.time(); so_new <- NULL; hit <- NA
for (i in seq_along(cands)) {
  r <- tryCatch(do.call(RunHarmony, c(list(object = so), cands[[i]])),
                error = function(e) {
                  say("[try %d] failed: %s", i, substr(conditionMessage(e), 1, 150)); NULL
                })
  if (!is.null(r)) { so_new <- r; hit <- i; break }
}
if (is.null(so_new)) stop("RunHarmony all candidates failed")
so <- so_new
say("[OK] Candidate %d successful; reductions: %s", hit, paste(names(so@reductions), collapse = ", "))
HRED <- if ("harmony" %in% names(so@reductions)) "harmony" else
        setdiff(names(so@reductions), c("pca", "umap"))[1]
say("Use reduction: %s | takes %.1fs", HRED,
    as.numeric(difftime(Sys.time(), t0, units = "secs")))

# ================= [4] After correction =================
har_emb <- Embeddings(so, HRED)[, DIMS]
say("\n-- [4] After correction (harmony 1:30) kNN(%d) --", KK)
t0 <- Sys.time()
m1 <- mix_stats(har_emb, so$patient, so$L1, so$L3, so$tissue)
say("Same patient %.4f | Same L1 %.4f | Same L3 %.4f | Same tissue %.4f [%.1fs]",
    m1["same_patient"], m1["same_L1"], m1["same_L3"], m1["same_tissue"],
    as.numeric(difftime(Sys.time(), t0, units = "secs")))

say("\n-- [5] Comparison table --")
say("Index Before Correction After Correction Random Baseline")
say("Ratio of neighbors with the patient (low is good) %.4f %.4f %.4f", m0["same_patient"], m1["same_patient"], rand_base(so$patient))
say("Same L1 neighbor ratio (high is good) %.4f %.4f %.4f", m0["same_L1"], m1["same_L1"], rand_base(so$L1))
say("Same L3 neighbor ratio (high is good) %.4f %.4f %.4f", m0["same_L3"], m1["same_L3"], rand_base(so$L3))
say("Proportion of neighbors in the same tissue (high is good) %.4f %.4f %.4f", m0["same_tissue"], m1["same_tissue"], rand_base(so$tissue))

# ================= [6] Overcorrection test =================
PAIRS <- c("P1", "P4", "P7", "P10", "P14", "P15", "P16")
say("\n-- [6] ★ Over-correction test: WD vs DD separability within the same patient --")
say("Interpretation: acc should be significantly higher than the majority class baseline base; if acc falls back to near base => the real difference is smoothed out.")
say("  (0.5 cannot serve as baseline: paired patients have uneven WD/DD cell numbers)")
say("  %-5s %7s %7s | %9s %9s %9s | %9s %9s %9s", "pat", "nWD", "nDD",
    "acc_pre", "base", "gain_pre", "acc_post", "gain_post", "ngain_post")
PRE <- POST <- NULL
for (p in PAIRS) {
  sel <- which(so$patient == p & so$tissue %in% c("DDLPS-WD", "DDLPS-DD"))
  lab <- ifelse(so$tissue[sel] == "DDLPS-WD", "WD", "DD")
  a <- classify_knn(pca_emb[sel, , drop = FALSE], lab)
  b <- classify_knn(har_emb[sel, , drop = FALSE], lab)
  say("  %-5s %7d %7d | %9.3f %9.3f %9.3f | %9.3f %9.3f %9.3f",
      p, sum(lab == "WD"), sum(lab == "DD"),
      a["acc"], a["base"], a["gain"], b["acc"], b["gain"], b["ngain"])
  PRE  <- rbind(PRE,  a); POST <- rbind(POST, b)
}
say("Average: acc %.3f -> %.3f | base %.3f | gain gain %.3f -> %.3f | normalized gain %.3f -> %.3f",
    mean(PRE[, "acc"]), mean(POST[, "acc"]), mean(PRE[, "base"]),
    mean(PRE[, "gain"]), mean(POST[, "gain"]),
    mean(PRE[, "ngain"]), mean(POST[, "ngain"]))

# ================= [7] Adipo diff internal (descriptive) =================
say("\n-- [7] ★ Descriptive observation: WD vs DD separability within Adipo diff (no decision) --")
say("  Note: if WD/DD differences were driven purely by composition, the Adipo diff class should be hard to separate internally;")
say("  this item is for Step 6/7 comparison only; decisions follow the pre-registered decomposition line.")
adipo <- which(so$L2 == "Adipo diff" & so$patient %in% PAIRS &
               so$tissue %in% c("DDLPS-WD", "DDLPS-DD"))
say("Adipo diff (within 7 matched patients) n = %d", length(adipo))
say("  %-5s %7s %7s | %9s %9s %9s | %9s %9s", "pat", "nWD", "nDD",
    "acc_pre", "acc_post", "base", "gain_pre", "gain_post")
gp <- gq <- numeric(0)
for (p in PAIRS) {
  sel <- adipo[so$patient[adipo] == p]
  if (length(sel) < 100) { say("%-5s n=%d <100, skip", p, length(sel)); next }
  lab <- ifelse(so$tissue[sel] == "DDLPS-WD", "WD", "DD")
  if (length(unique(lab)) < 2) { say("%-5s single tissue, skip", p); next }
  a <- classify_knn(pca_emb[sel, , drop = FALSE], lab)
  b <- classify_knn(har_emb[sel, , drop = FALSE], lab)
  say("  %-5s %7d %7d | %9.3f %9.3f %9.3f | %9.3f %9.3f",
      p, sum(lab == "WD"), sum(lab == "DD"),
      a["acc"], b["acc"], a["base"], a["gain"], b["gain"])
  gp <- c(gp, a["gain"]); gq <- c(gq, b["gain"])
}
if (length(gp)) say("Average gain: before correction %+.3f -> after correction %+.3f", mean(gp), mean(gq))

say("\n-- [7b] Cross-patient transferability (leave one patient: other 6 as reference, predict target patient) --")
transfer <- function(emb, pool, k = 15) {
  res <- NULL
  for (p in PAIRS) {
    tr <- pool[so$patient[pool] != p]; te <- pool[so$patient[pool] == p]
    if (length(te) < 100 || length(tr) < 100) next
    ltr <- ifelse(so$tissue[tr] == "DDLPS-WD", "WD", "DD")
    lte <- ifelse(so$tissue[te] == "DDLPS-WD", "WD", "DD")
    if (length(unique(ltr)) < 2 || length(unique(lte)) < 2) next
    nn <- FNN::get.knnx(emb[tr, , drop = FALSE], emb[te, , drop = FALSE], k = k)$nn.index
    pred <- apply(matrix(ltr[nn], nrow = length(te)), 1,
                  function(x) { tb <- table(x); names(tb)[which.max(tb)] })
    res <- rbind(res, c(acc = mean(pred == lte),
                        base = max(prop.table(table(lte))), n = length(te)))
  }
  if (is.null(res)) return(NULL)
  c(acc = mean(res[, "acc"]), base = mean(res[, "base"]),
    gain = mean(res[, "acc"] - res[, "base"]), n_test = sum(res[, "n"]))
}
pool_all <- which(so$patient %in% PAIRS & so$tissue %in% c("DDLPS-WD", "DDLPS-DD"))
tp0 <- transfer(pca_emb, pool_all); tp1 <- transfer(har_emb, pool_all)
say("  all WD/DD cells: before correction acc %.3f (base %.3f, gain %+.3f) -> after correction acc %.3f (base %.3f, gain %+.3f)",
    tp0["acc"], tp0["base"], tp0["gain"], tp1["acc"], tp1["base"], tp1["gain"])
ta0 <- transfer(pca_emb, adipo); ta1 <- transfer(har_emb, adipo)
if (!is.null(ta0) && !is.null(ta1)) {
  say("Adipo diff only: acc %.3f (base %.3f, gain %+.3f) before correction -> acc %.3f (base %.3f, gain %+.3f) after correction",
      ta0["acc"], ta0["base"], ta0["gain"], ta1["acc"], ta1["base"], ta1["gain"])
}

# ================= [8] harmony-UMAP =================
say("\n-- [8] RunUMAP (reduction = %s, dims = 1:30) --", HRED)
t0 <- Sys.time()
so <- RunUMAP(so, reduction = HRED, dims = DIMS,
              reduction.name = "umap.harmony", verbose = FALSE)
say("  done in %.1fs", as.numeric(difftime(Sys.time(), t0, units = "secs")))

purity <- function(emb, lab, n = 3000, k = 10, seed = 42) {
  set.seed(seed)
  ii <- sample(seq_len(nrow(emb)), min(n, nrow(emb)))
  e <- emb[ii, , drop = FALSE]; v <- as.character(lab[ii])
  nn <- FNN::get.knn(e, k = k)$nn.index
  mean(rowMeans(matrix(v[nn], nrow = length(ii)) == v))
}
uh <- Embeddings(so, "umap.harmony")
base_l3 <- rand_base(so$L3)
say("\n  L3 kNN purity (sample 3000, k=10): random baseline %.4f | harmony-UMAP %.4f (%.1fx)",
    base_l3, purity(uh, so$L3), purity(uh, so$L3) / base_l3)
say("L1 kNN purity: random baseline %.4f | harmony-UMAP %.4f (%.1fx)",
    rand_base(so$L1), purity(uh, so$L1), purity(uh, so$L1) / rand_base(so$L1))

# ================= [9] Save =================
out <- file.path(W, "s39_seurat.s4.rds")
say("\nsaving -> %s", out)
t0 <- Sys.time()
saveRDS(so, out, compress = "gzip")
say("saved: %.1f MB in %.1fs", file.size(out) / 1048576,
    as.numeric(difftime(Sys.time(), t0, units = "secs")))
say("\ntotal elapsed: %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins")))
say("\nDONE_S4")
sink()
