# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s504_pseudobulk_benchmark.R for the 2026-11 BIB submission;
# new in v1.2.0 -- the deconvolution branch did not exist in v1.1.0.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# s504_pseudobulk_benchmark.R  (v4, 2026-11-25)
# Ground-truth pseudobulk benchmark, stage 1: simulate mixtures, deconvolve with MuSiC.
#
# Why v4 replaced v3
#   v2/v3 pooled raw counts of resampled single cells. That mixture lives in
#   "sum counts, then normalise" space, while the signature is the mean of
#   PER-CELL CPM. With per-cell depths spanning 700-15,000 counts the two spaces
#   differ enough that no non-negative combination of compartment profiles could
#   reproduce the mixture (plain NNLS residual 25-79%), so the "true" fraction was
#   not identifiable and P12/P14 looked like algorithm failures when they were a
#   construction artifact.
#
# v4 design
#   * profiles: per patient x compartment mean of per-cell CPM, i.e. exactly the
#     space in which the signature matrix is built
#   * mixture : y = sum_k w_k * profile_k, then Poisson sequencing noise at a
#     fixed depth (20M reads), so the observable is a count matrix of realistic
#     size and w is identifiable by construction
#   * truth   : w (the adipocyte weight), by construction; no cell-vs-RNA
#     conversion needed because each profile is a per-cell mean
#   * hold-out: the 4 patients with the largest adipocyte pools; reference is
#     built from the other 13, so w still has to be recovered for a patient whose
#     compartment profiles are not in the reference span
#   * 3 Poisson replicates per cell, 4 patients x 6 fractions x 3 = 72 mixtures
#
# Writes: sim_counts.rds, sim_truth.csv, ref_holdout.rds,
#         benchmark_music.csv, benchmark_music.txt

# paths -- repository layout, see DATA_SOURCES.md
RES  <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "results")

suppressMessages({
  library(Matrix); library(data.table); library(SingleCellExperiment); library(MuSiC)
})

REF <- file.path(RES, "ref_sce.rds")
OUT <- RES
set.seed(20261125)

sce <- readRDS(REF)
map <- c(Adipocyte = "Adipocyte", AdipoDiff = "AdipoDiff", Tumour = "Tumour",
         T_NK = "Immune", B_plasma = "Immune", Myeloid = "Immune", Mast = "Immune",
         Endothelial = "Stromal", Pericyte_meso = "Stromal", RBC = "Stromal")
sce$ct <- factor(map[as.character(sce$cellType)])
COMP <- levels(sce$ct)

tab  <- as.data.table(as.data.frame(colData(sce)))[, .N, by = .(sample, ct)]
wide <- dcast(tab, sample ~ ct, value.var = "N", fill = 0)
setorder(wide, -Adipocyte)
hold <- wide$sample[1:4]
cat("hold-out (largest adipocyte pools):", paste(hold, collapse = ", "), "\n")

ref_sce <- sce[, !sce$sample %in% hold]
cat("reference:", ncol(ref_sce), "cells from", length(unique(ref_sce$sample)),
    "patients,", sum(ref_sce$ct == "Adipocyte"), "adipocytes\n")
saveRDS(ref_sce, file.path(OUT, "ref_holdout.rds"))

# ---- per patient x compartment mean of per-cell CPM -----------------------
# done in chunks so the dense conversion never exceeds a few hundred MB
cnt  <- counts(sce)
lib  <- colSums(cnt)
grp  <- paste(sce$sample, sce$ct, sep = "|")
key  <- unique(grp)
prof <- matrix(0, nrow = nrow(cnt), ncol = length(key),
               dimnames = list(rownames(cnt), key))
ncell <- setNames(integer(length(key)), key)
CH <- 500
for (s in seq(1, ncol(cnt), by = CH)) {
  e <- min(s + CH - 1, ncol(cnt))
  m <- as.matrix(cnt[, s:e, drop = FALSE])
  m <- t(t(m) / lib[s:e]) * 1e6
  g <- grp[s:e]
  sm <- rowsum(t(m), g, reorder = TRUE)          # groups x genes
  prof[, rownames(sm)] <- prof[, rownames(sm), drop = FALSE] + t(sm)
  ncell[rownames(sm)] <- ncell[rownames(sm)] + as.integer(table(g)[rownames(sm)])
}
prof <- prof / rep(ncell[colnames(prof)], each = nrow(prof))
cat("profiles:", paste(dim(prof), collapse = " x "), "\n")

# ---- simulate --------------------------------------------------------------
FR <- c(0.05, 0.10, 0.20, 0.40, 0.60, 0.80)
DEPTH <- 2e7
REP <- 3
sim <- list(); truth <- data.table()
for (p in hold) {
  pk <- paste(p, COMP, sep = "|")
  stopifnot(all(pk %in% colnames(prof)))
  obs <- as.numeric(wide[sample == p, COMP, with = FALSE][1, ])
  oth <- obs[COMP != "Adipocyte"]; names(oth) <- COMP[COMP != "Adipocyte"]
  for (f in FR) {
    w <- c(Adipocyte = f, oth / sum(oth) * (1 - f))
    w <- w[COMP]
    mu <- as.vector(prof[, paste(p, COMP, sep = "|")] %*% w) / 1e6 * DEPTH
    for (r in seq_len(REP)) {
      key <- sprintf("%s_f%02d_r%d", p, round(f * 100), r)
      sim[[key]] <- rpois(length(mu), mu)
      truth <- rbind(truth, data.table(sample = key, patient = p, rep = r,
                                       true = f, depth = DEPTH))
    }
  }
}
sim <- do.call(cbind, sim); rownames(sim) <- rownames(cnt)
cat("simulated mixtures:", paste(dim(sim), collapse = " x "), "\n")
saveRDS(sim, file.path(OUT, "sim_counts.rds"))
fwrite(truth, file.path(OUT, "sim_truth.csv"))

# ---- MuSiC ----------------------------------------------------------------
mus <- music_prop(bulk.mtx = sim, sc.sce = ref_sce, clusters = "ct",
                  samples = "sample", verbose = FALSE)
pm  <- mus$Est.prop.weighted
ev  <- merge(truth, data.table(sample = rownames(pm),
                               music = as.numeric(pm[, "Adipocyte"])), by = "sample")
ev  <- ev[order(patient, true, rep)]
fwrite(ev, file.path(OUT, "benchmark_music.csv"))

e <- ev$music - ev$true
sink(file.path(OUT, "benchmark_music.txt"))
cat("MuSiC, pseudobulk benchmark (reference excludes held-out patients)\n")
cat("hold-out:", paste(hold, collapse = ", "), "  mixtures:", nrow(ev), "\n")
cat(sprintf("RMSE = %.3f  bias = %+.3f  r = %.3f  slope = %.2f\n\n",
            sqrt(mean(e^2)), mean(e), cor(ev$true, ev$music),
            coef(lm(music ~ true, data = ev))[2]))
cat("mean signed error by true fraction:\n"); print(round(tapply(e, ev$true, mean), 3))
cat("\nby patient (mean signed error at each true fraction):\n")
print(dcast(ev[, .(m = mean(music - true)), by = .(patient, true)],
            patient ~ true, value.var = "m"), digits = 3)
cat("\nmean estimate by patient (overall):\n")
print(as.data.frame(ev[, .(true = mean(true), est = mean(music),
                           bias = mean(music - true)), by = patient]), digits = 3)
sink()
cat("done\n")
