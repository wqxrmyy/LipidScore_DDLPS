# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s514f2_reffree.R for the 2026-11 BIB submission;
# new in v1.2.0 -- the deconvolution branch did not exist in v1.1.0.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# s514f2 -- reference-free check, PPARG removed (PPARG is one of the six score genes)

# paths -- repository layout, see DATA_SOURCES.md
RES  <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "results")

suppressMessages(library(data.table))
cpm <- readRDS(file.path(RES, "bulk_cpm.rds"))
d <- fread(file.path(RES, "music5_qc_adj.csv"))
d <- d[match(colnames(cpm), sample)]
lg <- log2(cpm + 1)
SIX <- c("SREBF1","SCD","HMGCR","ACLY","PPARG","FASN")

PANELS <- list(
  full   = c("ADIPOQ","PLIN1","CIDEC","LEP","FABP4","LIPE","AQP7","GPD1","LPL"),
  core   = c("ADIPOQ","PLIN1","CIDEC","LEP"),
  string = c("ADIPOQ","PLIN1","CIDEC","LEP","FABP4","LIPE","AQP7","GPD1","LPL","CD36","SLC2A4","DGAT1","DGAT2","MLXIPL","CEBPA")
)
mk <- function(g) { g <- intersect(g, rownames(lg)); cat("  ", length(g), "genes:", paste(g, collapse=","), "\n")
  colMeans(t(scale(t(lg[g, ])))) }

for (nm in names(PANELS)) {
  cat("\n===", nm, "panel ===\n")
  p <- mk(PANELS[[nm]])
  cat(sprintf("  panel vs MuSiC fraction  r=%.3f\n", cor(p, d$Adipocyte)))
  cat(sprintf("  score vs panel (all 53)  r=%+.3f R2=%.3f P=%.2g\n",
              cor(d$score,p), cor(d$score,p)^2, cor.test(d$score,p)$p.value))
  for (cp in c("DD","WD","WDLPS","fat")) {
    s <- d$comp==cp; if (sum(s) < 5) next
    ct <- cor.test(d$score[s], p[s])
    cat(sprintf("     %-6s n=%2d r=%+.3f P=%.3g\n", cp, sum(s), ct$estimate, ct$p.value))
  }
}
cat("\n=== note: PPARG excluded from every panel here ===\n")
