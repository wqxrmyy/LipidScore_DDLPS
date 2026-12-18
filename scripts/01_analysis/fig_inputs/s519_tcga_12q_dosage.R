# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s519_tcga_12q_dosage.R for the 2026-11 BIB submission;
# new in v1.2.0. Emits the per-sample table that Figure 4 reads.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# s519_tcga_12q_dosage.R
# Purpose: produce PER-SAMPLE 12q13-15 dosage for Fig 4B and re-verify r = -0.090 / P = 0.534.
# Source: TCGA_clinical_real.csv column paper_avg.CN.12q13.15 (arm-level average copy number
#         across 12q13-15, supplied with the TCGA-SARC clinical table; 19-25 in this cohort).
#         The value is INHERITED, not recomputed from segments here -- same convention as the
#         copy-number clusters used in R4. Recorded because Fig 4B and R4 sentence 5 depend on it.
# Writes: results/fig4_12q_dosage.csv

# paths -- repository layout, see DATA_SOURCES.md
DATA <- Sys.getenv("LPS_DATA_ROOT", ".")
RES  <- file.path(DATA, "results")

suppressMessages(library(data.table))

RAW <- file.path(DATA, "data", "TCGA_SARC", "raw")
OUT <- file.path(RES, "fig4_12q_dosage.csv")

cl  <- fread(file.path(RAW, "TCGA_clinical_real.csv"))
sc  <- fread(file.path(RAW, "TCGA_Score.csv"))
num <- function(x) suppressWarnings(as.numeric(x))

d <- data.table(barcode = cl$barcode,
                cn_12q  = num(cl[["paper_avg.CN.12q13.15"]]),
                cn      = num(cl$paper_CN.cluster),
                purity  = num(cl$paper_purity),
                grade   = num(cl$paper_FNCLCC.grade))
d <- merge(d, data.table(barcode = sc$Sample, score = sc$Score), by = "barcode", all.x = TRUE)
stopifnot(sum(is.finite(d$score)) >= 48, sum(is.finite(d$cn_12q)) >= 48)

fwrite(d, OUT)

cat("n =", nrow(d), " score available:", sum(is.finite(d$score)),
    " 12q dosage available:", sum(is.finite(d$cn_12q)), "\n")
cat("12q dosage range:", paste(range(d$cn_12q, na.rm = TRUE), collapse = " - "), "\n\n")

ok <- is.finite(d$score) & is.finite(d$cn_12q)
ct <- cor.test(d$score[ok], d$cn_12q[ok])
cat(sprintf("score ~ 12q13-15 dosage : r = %+.3f  P = %.3f  n = %d\n",
            ct$estimate, ct$p.value, sum(ok)))
cat(sprintf("  Spearman rho = %+.3f  P = %.3f\n",
            cor(d$score[ok], d$cn_12q[ok], method = "spearman"),
            cor.test(d$score[ok], d$cn_12q[ok], method = "spearman")$p.value))

# 80% power detection limit, two-sided alpha 0.05, via Fisher z (exact for H0: rho = 0):
#   z_r = (z_{1-alpha/2} + z_{1-beta}) / sqrt(n - 3),  r = tanh(z_r)
n <- sum(ok)
z <- qnorm(0.975) + qnorm(0.80)
cat(sprintf("  80%% power detection limit at n=%d : |r| = %.3f\n", n, tanh(z / sqrt(n - 3))))

# by cluster, so Fig 4B can annotate whether the flatness is uniform
cat("\nby copy-number cluster:\n")
for (k in sort(unique(d$cn[is.finite(d$cn)]))) {
  s <- ok & d$cn == k
  if (sum(s) < 4) next
  cat(sprintf("  cluster %d  n=%2d  dosage mean %.1f  r(score,dosage) = %+.3f\n",
              as.integer(k), sum(s), mean(d$cn_12q[s]), cor(d$score[s], d$cn_12q[s])))
}
cat("\nwritten:", OUT, "\n")
