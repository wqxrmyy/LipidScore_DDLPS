# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s514_summary.R for the 2026-11 BIB submission;
# new in v1.2.0 -- the deconvolution branch did not exist in v1.1.0.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------


# paths -- repository layout, see DATA_SOURCES.md
RES  <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "results")

suppressMessages(library(data.table))
l <- fread(file.path(RES, "music5_lopo_gse221492.csv"))
q <- fread(file.path(RES, "music5_qc_adj.csv"))
m <- merge(l[, .(sample, comp, patient, leaked, Adip_LOPO=Adipocyte, Tumour_LOPO=Tumour)],
           q[, .(sample, Adip_full=Adipocyte, score, score_adj, libM, det)],
           by="sample")
cat("n =", nrow(m), "| leaked =", sum(m$leaked), "\n")

cat("\n=== 1. effect of removing the donor from the reference ===\n")
cat(sprintf("  r(full, LOPO) = %.4f | mean signed diff = %+.4f | mean |diff| = %.4f | max |diff| = %.4f\n",
            cor(m$Adip_full, m$Adip_LOPO), mean(m$Adip_LOPO-m$Adip_full),
            mean(abs(m$Adip_LOPO-m$Adip_full)), max(abs(m$Adip_LOPO-m$Adip_full))))
print(m[, .(n=.N, full=round(mean(Adip_full),3), lopo=round(mean(Adip_LOPO),3),
            mean_abs_diff=round(mean(abs(Adip_LOPO-Adip_full)),4),
            zeros_full=sum(Adip_full==0), zeros_lopo=sum(Adip_LOPO==0)), by=leaked])

cat("\n=== 2. score vs adipocyte, full reference vs LOPO ===\n")
for (lab in c("all 53","leaked 22","non-leaked 31")) {
  s <- switch(lab, "all 53"=m, "leaked 22"=m[leaked==TRUE], "non-leaked 31"=m[leaked==FALSE])
  a <- cor.test(s$score, s$Adip_full); b <- cor.test(s$score, s$Adip_LOPO)
  cat(sprintf("  %-15s n=%2d | full r=%+.3f (P=%.2g) | LOPO r=%+.3f (P=%.2g)\n",
              lab, nrow(s), a$estimate, a$p.value, b$estimate, b$p.value))
}

cat("\n=== 3. subset with detectable adipocytes (LOPO) ===\n")
for (thr in c(0, 0.01, 0.05)) {
  s <- m[Adip_LOPO > thr]
  if (nrow(s) < 5) next
  ct <- cor.test(s$score, s$Adip_LOPO)
  cat(sprintf("  Adip_LOPO > %.2f : n=%2d  r=%+.3f P=%.3g\n", thr, nrow(s), ct$estimate, ct$p.value))
}

cat("\n=== 4. by compartment (LOPO) ===\n")
print(m[, .(n=.N, zeros=sum(Adip_LOPO==0),
            r=round(suppressWarnings(cor(score, Adip_LOPO)),3),
            rho=round(suppressWarnings(cor(score, Adip_LOPO, method="spearman")),3),
            mean=round(mean(Adip_LOPO),3)), by=comp][order(-n)])

cat("\n=== 5. R2 ===\n")
cat(sprintf("  R2(score ~ Adip_full) = %.3f | R2(score ~ Adip_LOPO) = %.3f\n",
            summary(lm(score~Adip_full, m))$r.squared,
            summary(lm(score~Adip_LOPO, m))$r.squared))

cat("\n=== 6. samples whose fraction moved most ===\n")
print(head(m[order(-abs(Adip_LOPO-Adip_full)), .(sample, comp, Adip_full, Adip_LOPO,
            d=round(Adip_LOPO-Adip_full,3))], 8))
fwrite(m, file.path(RES, "lopo_compare.csv"))
