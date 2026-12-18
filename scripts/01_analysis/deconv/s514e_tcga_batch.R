# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s514e_tcga_batch.R for the 2026-11 BIB submission;
# new in v1.2.0 -- the deconvolution branch did not exist in v1.1.0.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# s514e_tcga_batch.R -- is the TCGA copy-number association a centre (TSS) artifact?

# paths -- repository layout, see DATA_SOURCES.md
DATA <- Sys.getenv("LPS_DATA_ROOT", ".")
RES  <- file.path(DATA, "results")

suppressMessages(library(data.table))
tc <- fread(file.path(DATA, "data", "TCGA_SARC", "raw", "TCGA_clinical_real.csv"))
g  <- fread(file.path(RES, "gate_tcga.csv"))
cat("gate_tcga cols:", paste(names(g), collapse=", "), "\n")
m <- merge(g, tc[, .(barcode, tss=substr(barcode,6,7), purity_tc=paper_purity)],
           by.x="sample", by.y="barcode", all.x=TRUE)
cat("merged n =", nrow(m), "\n")
print(m[, .N, by=tss][order(-N)])
cat("\n=== score ~ copy-number cluster, within the dominant centre (DX) ===\n")
for (tt in c("all","DX")) {
  s <- if (tt=="all") m else m[tss=="DX"]
  ct <- cor.test(s$score, s$cn)
  cat(sprintf("  %-4s n=%2d r=%+.3f P=%.3g\n", tt, nrow(s), ct$estimate, ct$p.value))
}
cat("\n=== adjusted for centre (TSS fixed effects) ===\n")
f1 <- lm(score ~ cn, m); f2 <- lm(score ~ cn + factor(tss), m)
cat(sprintf("  beta(cn) unadjusted = %+.3f (P=%.2g)\n", coef(summary(f1))["cn","Estimate"], coef(summary(f1))["cn","Pr(>|t|)"]))
cat(sprintf("  beta(cn) + centre   = %+.3f (P=%.2g)\n", coef(summary(f2))["cn","Estimate"], coef(summary(f2))["cn","Pr(>|t|)"]))
cat("\n=== CN cluster x centre table ===\n")
print(table(m$tss, m$cn))
cat("\n=== storage / plate proxies absent? ===\n")
cat("  columns available for batch: ", paste(intersect(c("tss","plate","center","batch","source_site"), names(m)), collapse=", "), "\n")
cat("\n=== grade is not a batch but is a confounder: score~cn adjusted for grade ===\n")
f3 <- lm(score ~ cn + factor(grade), m)
cat(sprintf("  beta(cn) + grade = %+.3f (P=%.2g)\n", coef(summary(f3))["cn","Estimate"], coef(summary(f3))["cn","Pr(>|t|)"]))
f4 <- lm(score ~ cn + factor(grade) + purity, m)
cat(sprintf("  beta(cn) + grade + purity = %+.3f (P=%.2g)\n", coef(summary(f4))["cn","Estimate"], coef(summary(f4))["cn","Pr(>|t|)"]))
