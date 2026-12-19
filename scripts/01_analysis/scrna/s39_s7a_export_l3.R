## =============================================================================
## DDLPS Reconstruction · Single Cell #39 Step 7a: Export "Sample × L3" pseudobulk
##  ---------------------------------------------------------------------------
## Purpose: The granularity sensitivity analysis of Step 7 requires three granularities of L1 / L2 / L3.
## Step 6 write output's cell_scores.csv.gz only contains L1/L2/subtype_code (**without L3**),
## Therefore, L3 is directly aggregated from the metadata of s6.rds - leaving no gap for primary analysis.
## Input: _work/s39_seurat.s6.rds
## Output: _work/s6/pseudobulk_sample_x_L3.csv/s39_s7a_report.txt
## =============================================================================

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({ library(Seurat) })
options(mc.cores = 1)

W   <- file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work")
OUT <- file.path(W, "s6")
LOG <- file.path(W, "s39_s7a_report.txt")
if (file.exists(LOG)) file.remove(LOG)
A <- function(...) {
  s <- paste0(...); cat(s, "\n", sep = "")
  cat(s, "\n", sep = "", file = LOG, append = TRUE)
}

A("===============================================================================")
A("Step 7a Export L3 pseudobulk", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
A("===============================================================================")

obj <- readRDS(file.path(W, "s39_seurat.s6.rds"))
A("dim = ", paste(dim(obj), collapse = " x "))
meta <- obj[[]]
A("meta column:", paste(colnames(meta), collapse = ", "))

need <- c("patient", "tissue", "L1", "L2", "L3", "score_ams", "score_aucell")
miss <- setdiff(need, colnames(meta))
if (length(miss)) stop("metadata missing column:", paste(miss, collapse = ", "))
A("All must be listed ✓")

meta$sample <- paste(meta$patient, meta$tissue, sep = "_")
A("Number of samples =", length(unique(meta$sample)))

## Assertion: 7 matching cases are complete (continue the protection of Step 6c - the group label must be measured)
PAIR <- c("P1", "P4", "P7", "P10", "P14", "P15", "P16")
tb <- table(meta$patient, meta$tissue)
A("")
A("-- Pairing integrity assertion --")
ok <- 0L
for (p in PAIR) {
  has_wd <- ("DDLPS-WD" %in% colnames(tb)) && tb[p, "DDLPS-WD"] > 0
  has_dd <- ("DDLPS-DD" %in% colnames(tb)) && tb[p, "DDLPS-DD"] > 0
  ok <- ok + (has_wd && has_dd)
  A(sprintf("  %-4s WD=%-5s DD=%-5s  %s", p,
            ifelse(has_wd, "ok", "MISS"), ifelse(has_dd, "ok", "MISS"),
            ifelse(has_wd && has_dd, "complete", "★Missing")))
}
A("Complete pairing:", ok, " / ", length(PAIR))
if (ok != length(PAIR)) stop("Pairing is incomplete, terminated")

agg <- function(col) {
  kf <- factor(paste(meta$sample, meta[[col]], sep = "|"))
  n  <- as.vector(table(kf))
  s  <- rowsum(cbind(ams = meta$score_ams, auc = meta$score_aucell),
               group = kf, reorder = TRUE)
  nm <- strsplit(rownames(s), "|", fixed = TRUE)
  df <- data.frame(
    key = rownames(s),
    n_cells = n,
    mean_score_ams = s[, "ams"] / n,
    mean_score_aucell = s[, "auc"] / n,
    sample = sapply(nm, `[`, 1),
    cls = sapply(nm, `[`, 2),
    stringsAsFactors = FALSE
  )
  names(df)[ncol(df)] <- col
  df
}

d3 <- agg("L3")
write.csv(d3, file.path(OUT, "pseudobulk_sample_x_L3.csv"), row.names = FALSE)
A("")
A("Sample xL3:", nrow(d3), "Rows | Number of L3 classes =", length(unique(d3$L3)),
  "  ->  s6/pseudobulk_sample_x_L3.csv")

## Control: The number of rows in L1/bucket should be consistent with the past (L1 needs to be confirmed by aggregation)
d1 <- agg("L1")
A("Control sample xL1:", nrow(d1), "row | L1 class number =", length(unique(d1$L1)))
A("Control sample xL2 (existing file) should be reviewed by the Python side")
A("")
A("DONE_STEP7A")
