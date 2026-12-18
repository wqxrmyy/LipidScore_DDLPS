# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s513_gates_tcga.R for the 2026-11 BIB submission;
# new in v1.2.0 -- the deconvolution branch did not exist in v1.1.0.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# s513_gates_tcga.R
# Gate 1: is the score-copy-number cluster association in TCGA-SARC explained by
#         adipocyte (or other non-tumour) content?
# Gate 2: does the score add prognostic information beyond standard pathology?
#   TCGA-SARC DDLPS, n = 50, 23 deaths.
# Adipocyte content estimated by MuSiC (DDLPS single-cell reference) and, as a
# non-circular sensitivity, by a marker panel of adipocyte-identity genes that
# are NOT members of the six-gene score.
# Writes: results/gate_tcga.csv, results/gate_tcga.txt

# paths -- repository layout, see DATA_SOURCES.md
DATA <- Sys.getenv("LPS_DATA_ROOT", ".")
RES  <- file.path(DATA, "results")

suppressMessages({
  library(data.table); library(Matrix); library(SingleCellExperiment)
  library(MuSiC); library(survival); library(org.Hs.eg.db); library(AnnotationDbi)
})

RAW <- file.path(DATA, "data", "TCGA_SARC", "raw")
OUT <- RES
REF <- file.path(OUT, "ref_sce.rds")

GENES <- c("SREBF1", "SCD", "HMGCR", "ACLY", "PPARG", "FASN")
MARK  <- c("ADIPOQ", "PLIN1", "CIDEC", "LEP", "LIPE", "GPD1")
CORE  <- c("ADIPOQ", "PLIN1", "CIDEC", "LEP")

lg  <- readRDS(file.path(RAW, "TCGA_LPS_real_log2cpm.rds"))
cnt <- readRDS(file.path(RAW, "TCGA_LPS_real_counts.rds"))
e6  <- readRDS(file.path(RAW, "TCGA_6genes_expr.rds"))
sc  <- fread(file.path(RAW, "TCGA_Score.csv"))
stopifnot(identical(colnames(lg), colnames(cnt)))
S <- colnames(lg)

score <- colMeans(t(scale(t(e6[GENES, , drop = FALSE]))))

# ---- symbol-level log2CPM (highest-mean row per symbol) ----
strip <- function(x) sub("\\..*$", "", x)
sym <- suppressMessages(mapIds(org.Hs.eg.db, keys = strip(rownames(lg)),
        keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
keep <- !is.na(sym)
mbar <- rowMeans(lg[keep, , drop = FALSE])
gs <- sym[keep]
ord <- order(gs, -mbar)
lgu <- lg[which(keep)[ord], , drop = FALSE]
rownames(lgu) <- gs[ord]
lgu <- lgu[!duplicated(rownames(lgu)), , drop = FALSE]

mscore <- function(g) {
  g <- g[g %in% rownames(lgu)]
  colMeans(t(scale(t(lgu[g, , drop = FALSE]))))
}
adip_mark <- mscore(MARK)
adip_core <- mscore(CORE)

# ---- MuSiC ----
cpm <- t(t(cnt) / colSums(cnt)) * 1e6
rownames(cpm) <- sym
cpm <- rowsum(cpm[keep, , drop = FALSE], group = sym[keep])
sce <- readRDS(REF)
map <- c(Adipocyte = "Adipocyte", AdipoDiff = "AdipoDiff", Tumour = "Tumour",
         T_NK = "Immune", B_plasma = "Immune", Myeloid = "Immune", Mast = "Immune",
         Endothelial = "Stromal", Pericyte_meso = "Stromal", RBC = "Stromal")
sce$ct <- factor(map[as.character(sce$cellType)])
cpm <- cpm[intersect(rownames(cpm), rownames(sce)), , drop = FALSE]
pr <- music_prop(bulk.mtx = cpm, sc.sce = sce, clusters = "ct",
                 samples = "sample", verbose = FALSE)
w <- as.data.table(as.data.frame(pr$Est.prop.weighted), keep.rownames = "sample")
w[, nontumour := Adipocyte + AdipoDiff + Immune + Stromal]

cl <- fread(file.path(RAW, "TCGA_clinical_real.csv"))
num <- function(x) suppressWarnings(as.numeric(x))
clin <- data.table(sample = cl$barcode, cn = num(cl$paper_CN.cluster),
                   purity = num(cl$paper_purity), grade = num(cl$paper_FNCLCC.grade),
                   mitotic = num(cl$paper_mitotic.rate),
                   OS_time = num(cl$OS_time), OS = num(cl$OS_status))
d <- data.table(sample = S, score = score, adip_mark = adip_mark, adip_core = adip_core,
                ADIPOQ = as.numeric(lgu["ADIPOQ", ]))
d <- merge(merge(d, clin, by = "sample", all.x = TRUE),
           w[, .(sample, Adipocyte, AdipoDiff, Tumour, Immune, Stromal, nontumour)],
           by = "sample", all.x = TRUE)

# ---- helpers ----
pcor <- function(x, y, Z) {
  Z <- as.matrix(Z); ok <- is.finite(x) & is.finite(y) & rowSums(!is.finite(Z)) == 0
  x <- x[ok]; y <- y[ok]; Z <- Z[ok, , drop = FALSE]
  A <- cbind(1, Z)
  rx <- resid(lm(x ~ A - 1)); ry <- resid(lm(y ~ A - 1))
  n <- length(x); k <- ncol(Z); df <- n - k - 2
  r <- cor(rx, ry); t <- r * sqrt(df / (1 - r * r))
  c(r = r, p = 2 * pt(-abs(t), df), n = n, df = df)
}
pc <- function(lab, x, y, covs = character(0)) {
  if (!length(covs)) {
    ok <- is.finite(x) & is.finite(y); ct <- cor.test(x[ok], y[ok])
    cat(sprintf("  %-46s r=%+.3f  P=%.2g  n=%d\n", lab, ct$estimate, ct$p.value, sum(ok)))
  } else {
    o <- pcor(x, y, as.data.frame(d)[, covs, drop = FALSE])
    cat(sprintf("  %-46s r=%+.3f  P=%.2g  n=%d (df=%d)\n", lab, o["r"], o["p"], o["n"], o["df"]))
  }
}
r2 <- function(f, dd = d) summary(lm(f, data = dd))$r.squared

sink(file.path(OUT, "gate_tcga.txt"))
cat("=== TCGA-SARC DDLPS  n =", nrow(d), " deaths =", sum(d$OS == 1), "===\n")
cat("score reproduces TCGA_Score.csv: cor =",
    round(cor(d$score, sc$Score[match(d$sample, sc$Sample)]), 8), "\n")
cat("clusters: "); print(table(d$cn))
cat("\n")

cat("--- G0. can adipocyte content even be estimated here? ---\n")
cat(sprintf("  ADIPOQ log2CPM        mean=%.2f  max=%.2f  zeros=%d/%d\n",
            mean(d$ADIPOQ), max(d$ADIPOQ), sum(d$ADIPOQ == 0), nrow(d)))
cat(sprintf("  PLIN1/CIDEC/LEP mean  %.2f / %.2f / %.2f\n",
            mean(lgu["PLIN1", ]), mean(lgu["CIDEC", ]), mean(lgu["LEP", ])))
cat(sprintf("  MuSiC Adipocyte       mean=%.4f  max=%.4f  zeros=%d/%d\n",
            mean(d$Adipocyte), max(d$Adipocyte), sum(d$Adipocyte == 0), nrow(d)))
cat(sprintf("  MuSiC nontumour       mean=%.3f  sd=%.3f  range %.3f-%.3f\n",
            mean(d$nontumour), sd(d$nontumour), min(d$nontumour), max(d$nontumour)))
cat(sprintf("  r(ADIPOQ, adip_mark)  %.3f   r(ADIPOQ, MuSiC Adipocyte)  %.3f\n",
            cor(d$ADIPOQ, d$adip_mark), cor(d$ADIPOQ, d$Adipocyte)))

cat("\n--- G1a. score ~ CN cluster (reproduce published values) ---\n")
pc("raw", d$score, d$cn)
pc("adj purity", d$score, d$cn, "purity")
pc("adj purity + grade + mitotic", d$score, d$cn, c("purity", "grade", "mitotic"))

cat("\n--- G1b. score ~ CN cluster, adjusted for adipocyte / non-tumour content ---\n")
pc("adj marker panel (6 adipocyte genes)", d$score, d$cn, "adip_mark")
pc("adj core panel (ADIPOQ/PLIN1/CIDEC/LEP)", d$score, d$cn, "adip_core")
pc("adj ADIPOQ alone", d$score, d$cn, "ADIPOQ")
pc("adj MuSiC nontumour", d$score, d$cn, "nontumour")
pc("adj purity + grade + mitotic + marker", d$score, d$cn,
   c("purity", "grade", "mitotic", "adip_mark"))
pc("adj purity + grade + mitotic + nontumour", d$score, d$cn,
   c("purity", "grade", "mitotic", "nontumour"))
sub <- d[ADIPOQ > 0]
pc("subset ADIPOQ>0: raw", sub$score, sub$cn)

cat("\n--- G1c. is there a confounder to remove at all? ---\n")
pc("cluster ~ marker panel", d$adip_mark, d$cn)
pc("cluster ~ nontumour", d$nontumour, d$cn)
pc("cluster ~ purity", d$purity, d$cn)
pc("score ~ marker panel", d$score, d$adip_mark)
pc("score ~ ADIPOQ", d$score, d$ADIPOQ)
pc("score ~ nontumour", d$score, d$nontumour)

cat("\n--- G1d. variance of the score ---\n")
cat(sprintf("  R2 score ~ cluster                     %.3f\n", r2(score ~ cn)))
cat(sprintf("  R2 score ~ marker panel                %.3f\n", r2(score ~ adip_mark)))
cat(sprintf("  R2 score ~ nontumour                   %.3f\n", r2(score ~ nontumour)))
cat(sprintf("  R2 score ~ cluster + marker            %.3f\n", r2(score ~ cn + adip_mark)))
cat(sprintf("  R2 score ~ cluster + purity + grade    %.3f\n", r2(score ~ cn + purity + grade)))

cat("\n--- G2. overall survival, Cox per 1-SD score ---\n")
d[, z_score := as.numeric(scale(score))]
d[, z_mark := as.numeric(scale(adip_mark))]
d[, z_nt := as.numeric(scale(nontumour))]
d[, z_pur := as.numeric(scale(purity))]
cox1 <- function(lab, rhs, dd) {
  m <- coxph(as.formula(paste("Surv(OS_time, OS) ~", rhs)), data = dd)
  s <- summary(m); k <- length(coef(m)); ev <- s$nevent
  cat(sprintf("  %-38s HR=%.2f (%.2f-%.2f) P=%.3g  n=%2d ev=%2d EPV=%4.1f  C=%.3f\n",
              lab, s$conf.int[1, 1], s$conf.int[1, 3], s$conf.int[1, 4],
              s$coefficients[1, 5], s$n, ev, ev / k, s$concordance[1]))
  m
}
dd <- d[is.finite(OS_time) & is.finite(OS)]
m0 <- cox1("score alone", "z_score", dd)
m1 <- cox1("score + grade", "z_score + grade", dd)
m2 <- cox1("score + grade + purity", "z_score + grade + z_pur", dd[is.finite(purity)])
m3 <- cox1("score + grade + nontumour", "z_score + grade + z_nt", dd)
cat("  -- adipocyte/non-tumour content alone --\n")
cox1("marker panel alone", "z_mark", dd)
cox1("nontumour alone", "z_nt", dd)

cat("\n--- G2b. incremental value over pathology (apparent, no optimism) ---\n")
base <- dd[, .(OS_time, OS, grade)]
b0 <- coxph(Surv(OS_time, OS) ~ grade, data = base)
b1 <- coxph(Surv(OS_time, OS) ~ grade + dd$z_score, data = base)
cat(sprintf("  grade only            C=%.3f\n", summary(b0)$concordance[1]))
cat(sprintf("  grade + score         C=%.3f   delta=%+.3f\n",
            summary(b1)$concordance[1], summary(b1)$concordance[1] - summary(b0)$concordance[1]))
lr <- anova(b0, b1)
cat(sprintf("  likelihood-ratio test P=%.4g  (chi2=%.2f, df=%d)\n",
            lr$`Pr(>|Chi|)`[2], lr$Chisq[2], lr$Df[2]))
wb <- dd[is.finite(purity)]
b2 <- coxph(Surv(OS_time, OS) ~ grade + z_pur, data = wb)
b3 <- coxph(Surv(OS_time, OS) ~ grade + z_pur + z_score, data = wb)
cat(sprintf("  grade+purity          C=%.3f  (n=%d)\n", summary(b2)$concordance[1], b2$n))
cat(sprintf("  grade+purity+score    C=%.3f   delta=%+.3f\n",
            summary(b3)$concordance[1], summary(b3)$concordance[1] - summary(b2)$concordance[1]))
lr2 <- anova(b2, b3)
cat(sprintf("  likelihood-ratio test P=%.4g\n", lr2$`Pr(>|Chi|)`[2]))
sink()

fwrite(d, file.path(OUT, "gate_tcga.csv"))
cat("written gate_tcga.csv / gate_tcga.txt\n")
