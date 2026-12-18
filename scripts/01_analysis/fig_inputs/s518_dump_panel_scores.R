# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s518_dump_panel_scores.R for the 2026-11 BIB submission;
# new in v1.2.0. Emits the per-sample table that Figure 3 reads.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# s518_dump_panel_scores.R
# Purpose: dump PER-SAMPLE values needed to draw Fig 3, which s514f2 only printed
#          as aggregate correlations.
#   Fig 3A  three reference-free panels vs score, per sample (WD subset highlighted)
#   Fig 3B  score by compartment with MuSiC adipocyte fraction and zero flags
#   Fig 3C  non-zero-adipocyte subset (r = 0.009)
#   Fig 3D  three panel definitions (r = 0.576 / 0.577 / 0.591 in WD, 0.618 all)
# Panels deliberately exclude PPARG (a member of the six-gene score).
# Writes: results/fig3_panel_scores.csv
# Guard: no numbers are computed differently from s514f2 -- same cpm, same z, same panels.

# paths -- repository layout, see DATA_SOURCES.md
RES  <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "results")

suppressMessages(library(data.table))

CPM <- file.path(RES, "bulk_cpm.rds")
QC  <- file.path(RES, "music5_qc_adj.csv")
OUT <- file.path(RES, "fig3_panel_scores.csv")

cpm <- readRDS(CPM)
d   <- fread(QC)
d   <- d[match(colnames(cpm), sample)]
stopifnot(!any(is.na(d$sample)))

lg <- log2(cpm + 1)

PANELS <- list(
  full   = c("ADIPOQ","PLIN1","CIDEC","LEP","FABP4","LIPE","AQP7","GPD1","LPL"),
  core   = c("ADIPOQ","PLIN1","CIDEC","LEP"),
  string = c("ADIPOQ","PLIN1","CIDEC","LEP","FABP4","LIPE","AQP7","GPD1","LPL",
             "CD36","SLC2A4","DGAT1","DGAT2","MLXIPL","CEBPA")
)

# z-score each gene across samples, then average within sample (= panel score)
mk <- function(g) {
  g <- intersect(g, rownames(lg))
  colMeans(t(scale(t(lg[g, , drop = FALSE]))))
}

out <- data.table(sample = d$sample, patient = d$patient, comp = d$comp,
                  score = d$score, score_adj = d$score_adj,
                  Adipocyte = d$Adipocyte, libM = d$libM, det = d$det)
for (nm in names(PANELS)) set(out, j = paste0("panel_", nm), value = mk(PANELS[[nm]]))
set(out, j = "ADIPOQ", value = as.numeric(lg["ADIPOQ", ]))
set(out, j = "zero_adip", value = as.integer(out$Adipocyte == 0))

fwrite(out, OUT)

# ---- verification: reproduce the values quoted in R3 ----
cat("n =", nrow(out), " compartments:", paste(names(table(out$comp)),
    table(out$comp), sep = "=", collapse = " "), "\n\n")
cat(sprintf("%-8s %-6s %4s %8s %8s\n", "panel", "subset", "n", "r", "P"))
for (nm in names(PANELS)) {
  p <- out[[paste0("panel_", nm)]]
  for (cp in c("ALL", "WD", "DD")) {
    s <- if (cp == "ALL") rep(TRUE, nrow(out)) else out$comp == cp
    ct <- cor.test(out$score[s], p[s])
    cat(sprintf("%-8s %-6s %4d %+8.3f %8.2g\n", nm, cp, sum(s), ct$estimate, ct$p.value))
  }
}
cat("\n-- panel vs MuSiC fraction (all 53) --\n")
for (nm in names(PANELS))
  cat(sprintf("  %-8s r=%.3f\n", nm, cor(out[[paste0("panel_", nm)]], out$Adipocyte)))

cat("\n-- zero inflation (two different quantities -- keep them apart) --\n")
cat(sprintf("  MuSiC Adipocyte == 0 : %d/%d\n", sum(out$Adipocyte == 0), nrow(out)))
nz <- out[Adipocyte > 0]
cat(sprintf("  within non-zero (n=%d), score ~ FRACTION : r = %+.3f  P=%.2g\n",
            nrow(nz), cor(nz$score, nz$Adipocyte), cor.test(nz$score, nz$Adipocyte)$p.value))
cat(sprintf("  within non-zero (n=%d), score ~ PANEL    : r = %+.3f  P=%.2g\n",
            nrow(nz), cor(nz$score, nz$panel_full), cor.test(nz$score, nz$panel_full)$p.value))
cat(sprintf("  score SD: DD %.3f (n=%d) | WD %.3f (n=%d) | fat %.3f (n=%d)\n",
            sd(out[comp == "DD"]$score), nrow(out[comp == "DD"]),
            sd(out[comp == "WD"]$score), nrow(out[comp == "WD"]),
            sd(out[comp == "fat"]$score), nrow(out[comp == "fat"])))
cat("\nwritten:", OUT, "\n")
