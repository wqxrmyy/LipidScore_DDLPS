# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s509_loo_bias.R for the 2026-11 BIB submission;
# new in v1.2.0 -- the deconvolution branch did not exist in v1.1.0.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# s509_loo_bias.R
# Leave-one-patient-out across all 17 patients of GSE221493.
# Question: is the per-patient bias of MuSiC predicted by how far that patient's
# adipocyte transcriptome departs from the reference? If yes, the bias is not
# random noise but a measurable property of the signature transfer, which is what
# makes a "qualification / benchmarking" paper possible.
#
# Construction is identical to s504 v4 (per-cell CPM profiles, Poisson 20M reads),
# with one replicate per fraction to keep 17 runs affordable.
#
# Writes: loo_bias.csv, loo_bias.txt

# paths -- repository layout, see DATA_SOURCES.md
RES  <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "results")

suppressMessages({
  library(Matrix); library(data.table); library(SingleCellExperiment); library(MuSiC)
})

OUT <- RES
set.seed(20261125)

sce <- readRDS(file.path(OUT, "ref_sce.rds"))
map <- c(Adipocyte = "Adipocyte", AdipoDiff = "AdipoDiff", Tumour = "Tumour",
         T_NK = "Immune", B_plasma = "Immune", Myeloid = "Immune", Mast = "Immune",
         Endothelial = "Stromal", Pericyte_meso = "Stromal", RBC = "Stromal")
sce$ct <- factor(map[as.character(sce$cellType)])
COMP <- levels(sce$ct)
PAT  <- sort(unique(as.character(sce$sample)))

# ---- profiles: per patient x compartment mean of per-cell CPM --------------
cnt <- counts(sce); lib <- colSums(cnt)
grp <- paste(sce$sample, sce$ct, sep = "|")
key <- unique(grp)
prof <- matrix(0, nrow = nrow(cnt), ncol = length(key),
               dimnames = list(rownames(cnt), key))
ncell <- setNames(integer(length(key)), key)
for (s in seq(1, ncol(cnt), by = 500)) {
  e <- min(s + 499, ncol(cnt))
  m <- as.matrix(cnt[, s:e, drop = FALSE])
  m <- t(t(m) / lib[s:e]) * 1e6
  g <- grp[s:e]
  sm <- rowsum(t(m), g, reorder = TRUE)
  prof[, rownames(sm)] <- prof[, rownames(sm), drop = FALSE] + t(sm)
  ncell[rownames(sm)] <- ncell[rownames(sm)] + as.integer(table(g)[rownames(sm)])
}
prof <- prof / rep(ncell[colnames(prof)], each = nrow(prof))

# ---- per-patient adipocyte marker content and distance from the rest -------
mk <- intersect(c("ADIPOQ", "PLIN1", "FABP4", "CIDEC", "LEP"), rownames(prof))
adip_keys <- paste(PAT, "Adipocyte", sep = "|")
adip_keys <- adip_keys[adip_keys %in% colnames(prof)]
cat("patients with an adipocyte profile:", length(adip_keys), "\n")

marker_mean <- sapply(adip_keys, function(k) mean(log2(prof[mk, k] + 1)))
adip_prof   <- prof[, adip_keys, drop = FALSE]

FR  <- c(0.05, 0.10, 0.20, 0.40, 0.60, 0.80)
DEPTH <- 2e7
res <- list()
for (p in sub("\\|.*", "", adip_keys)) {
  others <- setdiff(PAT, p)
  ref <- sce[, as.character(sce$sample) %in% others]
  # the held-out patient's own compartment mix for the non-adipocyte part
  obs <- as.numeric(table(sce$ct[as.character(sce$sample) == p])[COMP])
  names(obs) <- COMP
  obs[is.na(obs)] <- 0
  oth <- obs[COMP != "Adipocyte"]; names(oth) <- COMP[COMP != "Adipocyte"]
  sim <- sapply(FR, function(f) {
    w <- c(Adipocyte = f, oth / sum(oth) * (1 - f)); w <- w[COMP]
    mu <- as.vector(prof[, paste(p, COMP, sep = "|")] %*% w) / 1e6 * DEPTH
    rpois(length(mu), mu)
  })
  rownames(sim) <- rownames(cnt)
  # MuSiC normalises each gene across the mixture; a gene that is zero in every
  # column of this 6-sample block would give 0/0 and abort the whole run
  sim <- sim[rowSums(sim) > 0, , drop = FALSE]
  mus <- music_prop(bulk.mtx = sim, sc.sce = ref, clusters = "ct",
                    samples = "sample", verbose = FALSE)
  est <- mus$Est.prop.weighted[, "Adipocyte"]
  res[[p]] <- data.table(patient = p, true = FR, est = as.numeric(est),
                         marker = marker_mean[paste(p, "Adipocyte", sep = "|")],
                         n_adipocyte = obs["Adipocyte"])
  cat(sprintf("%-4s n_ad=%3d marker=%5.2f  bias=%+.3f\n", p, obs["Adipocyte"],
              marker_mean[paste(p, "Adipocyte", sep = "|")], mean(est - FR)))
}
d <- rbindlist(res)
# distance of each patient's adipocyte profile from the mean of the others
dist <- sapply(sub("\\|.*", "", adip_keys), function(p) {
  o <- setdiff(adip_keys, paste(p, "Adipocyte", sep = "|"))
  1 - cor(log2(adip_prof[, paste(p, "Adipocyte", sep = "|")] + 1),
          rowMeans(log2(adip_prof[, o, drop = FALSE] + 1)),
          method = "pearson")
})
d[, dist := dist[patient]]
fwrite(d, file.path(OUT, "loo_bias.csv"))

sink(file.path(OUT, "loo_bias.txt"))
cat("Leave-one-patient-out,", length(unique(d$patient)), "patients x", length(FR),
    "fractions\n\n")
cat(sprintf("overall RMSE = %.3f  bias = %+.3f  slope = %.2f\n",
            sqrt(mean((d$est - d$true)^2)), mean(d$est - d$true),
            coef(lm(est ~ true, data = d))[2]))
cat("\nper-patient bias vs adipocyte marker content (n =", length(unique(d$patient)), ")\n")
per <- d[, .(bias = mean(est - true), marker = marker[1], dist = dist[1],
             n_adipocyte = n_adipocyte[1]), by = patient][order(-bias)]
print(as.data.frame(per), digits = 3)
cat(sprintf("\nSpearman bias ~ marker content : rho = %.3f, P = %.3g\n",
            cor(per$bias, per$marker, method = "spearman"),
            cor.test(per$bias, per$marker, method = "spearman")$p.value))
cat(sprintf("Spearman bias ~ profile distance: rho = %.3f, P = %.3g\n",
            cor(per$bias, per$dist, method = "spearman"),
            cor.test(per$bias, per$dist, method = "spearman")$p.value))
cat(sprintf("Pearson  bias ~ marker content : r = %.3f\n",
            cor(per$bias, per$marker)))
sink()
cat("done\n")
