# s211 - D3(a) uses official TCGA-SARC gene-level copy number for independent re-clustering to replace the "not re-clustered" limitation.
#
# enter
# ----
#   _work/s199_cnv/<participant>.tsv   GDC ASCAT2 gene-level copy number
# Columns: gene_id/gene_name/chromosome/start/end/copy_number/min_copy_number/max_copy_number
# copy_number is the **total number of integer copies**
#
# v4 revision (2026-09-28)
# -------------------
# [1] Gene coverage coverage check (key, determines sample selection)
# Not all of GDC's batch of ASCAT2 files are complete. Actual measurement:
# TCGA-DX-A3U6 26,147 genes, only covering chr1-chr8 → **truncated** (last row and residual row)
# TCGA-DX-AB36 24,848 genes, only covers chr1-chr8 → **truncated** (last line = ENSG000001, chromosome missing)
# The other 2 cases have about 60,200 genes, covering chr1-chr22 but lacking chrX
# The remaining 46 cases cover chr1-chr22 + chrX (including chrY)
# ⇒ **Cannot** use "Intersection of all 50 cases" for primary analysis: the intersection is truncated and the samples are reduced to 24,234 genes and all fall in chr1-chr8.
# Lose the entire chr12q (12q13-15 amplification of DDLPS, where MDM2/CDK4 is located) - convention is not available.
# ⇒ primary analysis 46 cases (complete chromosome coverage) × intersection; sensitivity analysis 48 cases (those lacking only chrX are then included).
# [2] Tag renumbering bug fixed
# `order(tapply(...))` loses names → original writing `names(ordc)[ordc]` is always NULL → redirects the label to all NA.
# [3] **Full-k matrix reporting (anti-selective reporting)**
# Two features convention × k = 2..6 All evaluated: scale / r(score) / KW / Cramér's V vs published / ARI vs published.
# Feature convention: (a) Gene level top-5000 highly variable genes; (b) Chromosome level (median CN of 23 chromosomes) - close to DDLPS
# The biology of arm-level amplification is also a conventional scale for SARC-like CN typing.
# [4] Non-limited value protection: when CN = 0, log2 outputs -Inf, the entire line is eliminated and the number is reported.
#
# Usage: Rscript s211_D3_cnv_consensus_clustering.R
suppressMessages({
  library(ConsensusClusterPlus)
})

OUT <- "s211_out"
dir.create(OUT, showWarnings = FALSE)
CN_DIR <- "s199_cnv"
CLIN <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "1", "data", "raw", "TCGA_clinical_real.csv")
SCORE <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "1", "data", "raw", "TCGA_Score.csv")
SEED <- 20260928L
TOPN <- 5000L
KSET <- 2:6

say <- function(...) cat(..., "\n", sep = "")
rule <- function(t) cat("\n", strrep("=", 78), "\n== ", t, "\n", strrep("=", 78), "\n", sep = "")

ari <- function(a, b) {
  tb <- table(a, b); n <- sum(tb)
  sij <- sum(choose(tb, 2))
  sa <- sum(choose(rowSums(tb), 2)); sb <- sum(choose(colSums(tb), 2))
  exp <- sa * sb / choose(n, 2); mx <- (sa + sb) / 2
  (sij - exp) / (mx - exp)
}
pacf <- function(M) { m <- M[lower.tri(M)]; mean(m > 0.1 & m < 0.9) }
norm_chr <- function(x) ifelse(grepl("^chr", x), x, paste0("chr", x))

## ---------------- 0. Read + Cover coverage check ----------------
rule("0. Read copy number matrix and gene coverage coverage check")
files <- list.files(CN_DIR, pattern = "[.]tsv$", full.names = TRUE)
parts <- sub("[.]tsv$", "", basename(files))
say("Number of files =", length(files))

lst <- vector("list", length(files)); names(lst) <- parts
rows_v <- integer(length(files)); names(rows_v) <- parts
nchr_v <- integer(length(files)); names(nchr_v) <- parts
covers_auto <- logical(length(files)); names(covers_auto) <- parts
covers_x <- logical(length(files)); names(covers_x) <- parts
chrom_map <- NULL
for (i in seq_along(files)) {
  d <- read.delim(files[i], stringsAsFactors = FALSE, check.names = FALSE)
  rows_v[i] <- nrow(d)
  v <- suppressWarnings(as.numeric(d$copy_number))
  ok <- !is.na(v)
  if (any(duplicated(d$gene_id[ok]))) ok <- ok & !duplicated(d$gene_id)
  x <- setNames(v[ok], d$gene_id[ok])
  lst[[i]] <- x
  ch <- unique(d$chromosome[ok])
  nchr_v[i] <- length(ch); covers_auto[i] <- "chr22" %in% ch; covers_x[i] <- "chrX" %in% ch
  if (is.null(chrom_map) || length(x) > length(chrom_map)) {
    chrom_map <- setNames(d$chromosome[ok], d$gene_id[ok])
  }
  say(sprintf("%-16s row=%-6d effective gene=%-6d chromosome=%-3d to=%-6s %s",
              parts[i], nrow(d), length(x), nchr_v[i],
              if (nchr_v[i] == 0) "-" else ch[length(ch)],
              if (!covers_auto[i]) "**Truncated (not to chr22)**" else if (!covers_x[i]) "Missing chrX" else ""))
}

trunc <- parts[!covers_auto]
part_pri <- parts[covers_auto & covers_x]
part_s48 <- parts[covers_auto]
say("\ntruncated samples = ", length(trunc), ": ", paste(trunc, collapse = ", "))
say("primary analysis =", length(part_pri), "Example (chromosomes intact); sensitivity analysis =", length(part_s48), "Example (then include those missing only chrX)")
say("※ The whole 50-case convention is abandoned: the intersection is truncated and the samples are pressed to chr1-chr8, and the entire chr12q amplification will be lost.")

mk <- function(ids) {
  g <- Reduce(intersect, lapply(ids, function(p) names(lst[[p]])))
  m <- sapply(ids, function(p) lst[[p]][g]); rownames(m) <- g; m
}
cn <- mk(part_pri); chrom <- chrom_map[rownames(cn)]
cn48 <- mk(part_s48); chrom48 <- chrom_map[rownames(cn48)]
say("\n[Primary] ", length(part_pri), " cases x intersection = ", nrow(cn), " genes; covering ",
    length(unique(norm_chr(chrom))), "chromosome")
say("[sensitivity analysis]", length(part_s48), "Example × intersection =", nrow(cn48), "gene; coverage",
    length(unique(norm_chr(chrom48))), "chromosome")

## ---------------- 1. Clinical and scoring ----------------
rule("1. Clinical labeling and scoring")
clin <- read.csv(CLIN, fileEncoding = "UTF-8-BOM", check.names = FALSE)
sc <- read.csv(SCORE, stringsAsFactors = FALSE)
say("clinical n =", nrow(clin), "| Score n =", nrow(sc))
part_of <- function(bc) paste(strsplit(bc, "-")[[1]][1:3], collapse = "-")
clin$participant <- vapply(clin$barcode, part_of, "")
sc$participant <- vapply(sc$Sample, part_of, "")
pub_map <- setNames(as.numeric(clin$paper_CN.cluster), clin$participant)
sc_map <- setNames(sc$Score, sc$participant)
say("Published CN cluster distribution (all 50 cases):",
    paste(names(table(clin$paper_CN.cluster)), as.integer(table(clin$paper_CN.cluster)),
          sep = "=", collapse = "  "))
say("Labels of excluded samples:", paste(sprintf("%s=%s", c(trunc, setdiff(parts, c(part_pri, trunc))),
                                     pub_map[c(trunc, setdiff(parts, c(part_pri, trunc)))]), collapse = "  "))
say("primary analysis n =", length(part_pri), "：", paste(names(table(pub_map[part_pri])),
                                               as.integer(table(pub_map[part_pri])), sep = "=", collapse = "  "))
say("※ The original SARC CN cluster is marked {2, 3, 6}, and Pearson r is coded according to its numerical value (following the current manuscript convention)")

## ---------------- 2. Reappearance Gate ----------------
rule("2. Recurrence gate (published label vs score, 50 cases in total)")
g_pub <- pub_map[names(sc_map)]; g_scv <- sc_map[names(sc_map)]
r_pub <- cor(g_scv, g_pub); p_pub <- cor.test(g_scv, g_pub)$p.value
rho_pub <- cor(g_scv, g_pub, method = "spearman")
say(sprintf("  r(score, published cluster) = %.4f  P = %.3g  (current manuscript reports 0.535 / 6.2e-05)", r_pub, p_pub))
say(sprintf("Spearman rho = %.4f (current manuscript reports 0.453)", rho_pub))
ok_gate <- abs(r_pub - 0.535) < 0.001 && abs(rho_pub - 0.453) < 0.001
say("Recurrence Gate:", ifelse(ok_gate, "OK", "FAIL"))
if (!ok_gate) stop("Recurrence gate failed: There is a problem with data alignment, check first and then run.")

## ---------------- 3. Feature construction ----------------
rule("3. Feature construction")
base <- apply(cn, 2, median, na.rm = TRUE)
say("In-sample median CN range =", sprintf("%.1f - %.1f", min(base), max(base)), "(reflects whole-genome ploidy)")
L <- log2(sweep(cn, 2, base, "/"))
nf <- !is.finite(L)
if (any(nf)) { keep <- rowSums(nf) == 0; say("Non-finite values (CN = 0, etc.) knockout genes =", sum(!keep)); L <- L[keep, , drop = FALSE]; chrom <- chrom[keep] }
L <- L - rowMeans(L)
v <- apply(L, 1, var); o <- order(v, decreasing = TRUE); sel <- o[seq_len(min(TOPN, length(o)))]
Xgene <- L[sel, , drop = FALSE]
say("Feature A (gene level): top-", nrow(Xgene), "Highly variable genes (variance lower bound =", sprintf("%.4f", v[sel[length(sel)]]), "）")
chrk <- norm_chr(chrom)
ord_chr <- c(paste0("chr", 1:22), "chrX", "chrY")
chrk <- factor(chrk, levels = ord_chr[ord_chr %in% unique(chrk)])
Xchr <- do.call(rbind, lapply(levels(chrk), function(a) colMeans(L[chrk == a, , drop = FALSE])))
rownames(Xchr) <- levels(chrk)
say("Feature B (chromosome level):", nrow(Xchr), "The median gene CN of each chromosome (", paste(levels(chrk), collapse = ","), "）")

## ---------------- 4. Full k matrix ----------------
rule("4. Consensus clustering (two features convention × k = 2..6)")
evalk <- function(res, k, cn) {
  cl <- res[[k]]$consensusClass
  sn <- names(cl); if (is.null(sn)) sn <- colnames(cn)
  y <- sc_map[sn]; p <- pub_map[sn]
  tv <- tapply(y, cl, mean, na.rm = TRUE); o2 <- order(tv)
  lk <- setNames(seq_along(o2), names(tv)[o2])
  clo <- setNames(as.integer(lk[as.character(cl)]), sn)
  tab <- table(derived = clo, published = p)
  tab <- tab[rowSums(tab) > 0, colSums(tab) > 0, drop = FALSE]
  ch <- tryCatch(chisq.test(tab, simulate.p.value = TRUE, B = 10000), error = function(e) NULL)
  cramv <- if (is.null(ch)) NA_real_ else sqrt(as.numeric(ch$statistic) / (sum(tab) * (min(dim(tab)) - 1)))
  chp <- if (is.null(ch)) NA_real_ else ch$p.value
  kw <- kruskal.test(y ~ factor(clo))
  list(k = k, cluster = clo, samples = sn, tab = tab, sizes = as.integer(table(clo)),
       r = cor(y, clo), p = cor.test(y, clo)$p.value, KW_H = as.numeric(kw$statistic), KW_P = kw$p.value,
       cramv = cramv, chi_p = chp, ari = ari(clo, p))
}
run_set <- function(X, cn, tag) {
  say("\n-- ", tag, "：", nrow(X), "Feature x", ncol(X), "sample")
  res <- ConsensusClusterPlus(as.matrix(X), maxK = max(KSET), reps = 1000, pItem = 0.8, pFeature = 0.8,
                              clusterAlg = "hc", distance = "euclidean",
                              innerLinkage = "ward.D2", finalLinkage = "ward.D2",
                              seed = SEED, plot = NULL, verbose = FALSE)
  pacv <- sapply(KSET, function(k) pacf(res[[k]]$consensusMatrix)); names(pacv) <- paste0("k", KSET)
  say("   PAC：", paste(sprintf("%s=%.4f", names(pacv), pacv), collapse = "  "))
  ev <- lapply(KSET, function(k) evalk(res, k, cn)); names(ev) <- paste0("k", KSET)
  for (k in KSET) {
    e <- ev[[paste0("k", k)]]
    say(sprintf("k=%d | Scale %s | r(score)=%.4f (P=%.3g) | KW P=%.3g | Cramér's V=%.4f (P=%.3g) | ARI=%.4f",
                k, paste(e$sizes, collapse = "/"), e$r, e$p, e$KW_P, e$cramv, e$chi_p, e$ari))
  }
  list(res = res, pac = pacv, ev = ev, tag = tag, nX = nrow(X), cn = cn, samples = colnames(X))
}

Rg <- run_set(Xgene, cn, "Feature A: Gene level top-5000")
Rc <- run_set(Xchr, cn, "Feature B: Chromosome-level 23 features")

## sensitivity analysis: 48 cases (gene level)
base48 <- apply(cn48, 2, median, na.rm = TRUE)
L48 <- log2(sweep(cn48, 2, base48, "/")); nf48 <- !is.finite(L48)
if (any(nf48)) L48 <- L48[rowSums(nf48) == 0, , drop = FALSE]
L48 <- L48 - rowMeans(L48)
v48 <- apply(L48, 1, var); o48 <- order(v48, decreasing = TRUE)
Xg48 <- L48[o48[seq_len(min(TOPN, length(o48)))], , drop = FALSE]
Rs <- run_set(Xg48, cn48, "sensitivity analysis: 48 cases × gene level top-5000")

## ---------------- 5. write output ----------------
rule("5. Products")
row_of <- function(RS, setlab, ns) {
  do.call(rbind, lapply(KSET, function(k) {
    e <- RS$ev[[paste0("k", k)]]
    data.frame(set = setlab, k = k, n_samples = ns, n_features = RS$nX,
               sizes = paste(e$sizes, collapse = "/"),
               r_score = e$r, p_score = e$p, KW_P = e$KW_P,
               cramersV_vs_pub = e$cramv, chi_p = e$chi_p, ARI_vs_pub = e$ari,
               pac = RS$pac[[paste0("k", k)]], stringsAsFactors = FALSE)
  }))
}
summ <- rbind(row_of(Rg, "gene_top5000_primary46", length(part_pri)),
              row_of(Rc, "chromosome23_primary46", length(part_pri)),
              row_of(Rs, "gene_top5000_sens48", length(part_s48)))
write.csv(summ, file.path(OUT, "D3_cnv_summary.csv"), row.names = FALSE)

mkout <- function(RS) data.frame(participant = RS$samples, score = sc_map[RS$samples],
                                 published_cluster = pub_map[RS$samples],
                                 derived_gene_k3 = RS$ev[["k3"]]$cluster,
                                 derived_gene_kPACmin = RS$ev[[paste0("k", as.integer(sub("k", "", names(which.min(RS$pac)))) )]]$cluster,
                                 stringsAsFactors = FALSE)
write.csv(mkout(Rg), file.path(OUT, "D3_cnv_derived_clusters_gene.csv"), row.names = FALSE)
o4 <- data.frame(participant = Rc$samples, score = sc_map[Rc$samples],
                 published_cluster = pub_map[Rc$samples],
                 derived_chrom_k2 = Rc$ev[["k2"]]$cluster, derived_chrom_k3 = Rc$ev[["k3"]]$cluster,
                 derived_chrom_k4 = Rc$ev[["k4"]]$cluster, stringsAsFactors = FALSE)
write.csv(o4, file.path(OUT, "D3_cnv_derived_clusters_chromosome.csv"), row.names = FALSE)
write.csv(as.data.frame.matrix(Rg$ev[["k3"]]$tab), file.path(OUT, "D3_cnv_contingency_gene_k3.csv"))
write.csv(as.data.frame.matrix(Rc$ev[["k3"]]$tab), file.path(OUT, "D3_cnv_contingency_chrom_k3.csv"))

cov <- data.frame(participant = parts, rows_raw = as.integer(rows_v),
                  n_genes_effective = vapply(lst, length, 0L), n_chromosomes = as.integer(nchr_v),
                  covers_autosomes = covers_auto, covers_chrX = covers_x,
                  in_primary46 = parts %in% part_pri, in_sens48 = parts %in% part_s48,
                  stringsAsFactors = FALSE)
write.csv(cov, file.path(OUT, "D3_cnv_gene_coverage.csv"), row.names = FALSE)
saveRDS(list(gene = Rg, chrom = Rc, sens48 = Rs), file.path(OUT, "D3_cnv_ccp.rds"))

say("Already written:", paste(list.files(OUT), collapse = ", "))
say("\nDone.")
