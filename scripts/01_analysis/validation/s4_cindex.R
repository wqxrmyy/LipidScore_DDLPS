# ============================================================
# S4 - discrimination-metric convention check
#   1) true Harrell C-index (survival::concordance)
#   2) naive fixed-time AUC as in the manuscript (Figure 6 approach, no IPCW)
#   3) proper time-dependent AUC (timeROC, IPCW)
#   cohorts: TCGA-SARC (OS, n=50) / GSE30929 all (DFS, n=140) / GSE30929 DDLPS (DFS, n=40)
# ============================================================
suppressWarnings(suppressMessages({
  library(survival)
  library(pROC)
}))
setwd(file.path(Sys.getenv("LPS_DATA_ROOT", "."), "1"))
set.seed(20260917)

cat("==================== environment ====================\n")
cat("R:", R.version.string, "\n")
for (p in c("survival", "pROC", "timeROC", "survivalROC", "riskRegression")) {
  cat(sprintf("  %-16s %s\n", p, requireNamespace(p, quietly = TRUE)))
}
options(width = 200)

# ---------- 1. TCGA ----------
scores <- read.csv("data/results/02_feature_scores.csv", row.names = 1)
clinical <- read.csv("data/results/03_clinical_outcomes.csv", row.names = 1)
tc <- clinical[clinical$Cohort == "TCGA", , drop = FALSE]
tc <- tc[!is.na(tc$OS_time) & !is.na(tc$OS_status), , drop = FALSE]
tc$score <- scores[rownames(tc), "Lipid_Metabolism_Score"]
tc$t_yr <- tc$OS_time / 365
cat("\n==================== TCGA-SARC (OS) ====================\n")
cat("n =", nrow(tc), " events =", sum(tc$OS_status), " median follow-up (years) =",
    round(median(tc$t_yr), 2), " max =", round(max(tc$t_yr), 2), "\n")

harrell <- function(t, e, s, label) {
  fit <- survConcordance(Surv(t, e) ~ s)
  cval <- fit$concordance
  # standard error: use the variance component of concordance() (requires survival >= 3.0)
  se <- tryCatch({
    cf <- concordance(Surv(t, e) ~ s)
    sqrt(cf$var)
  }, error = function(e) NA_real_)
  cat(sprintf("  [true Harrell C] %-22s C = %.4f  (SE %.4f, 95%%CI %.3f-%.3f)\n",
              label, cval, se, cval - 1.96 * se, cval + 1.96 * se))
  invisible(cval)
}

c_tcga <- harrell(tc$t_yr, tc$OS_status, tc$score, "TCGA-SARC OS")

# ---------- 2. naive time-point AUC as in the manuscript ----------
naive_auc <- function(time, status, score, yr) {
  st <- ifelse(time <= yr & status == 1, 1, ifelse(time > yr, 0, NA))
  ok <- !is.na(st)
  if (sum(ok) > 10 && length(unique(st[ok])) == 2) {
    r <- roc(st[ok], score[ok], quiet = TRUE)
    return(list(auc = as.numeric(auc(r)), n = sum(ok), npos = sum(st[ok] == 1)))
  }
  list(auc = NA, n = sum(ok), npos = NA)
}
cat("\n  --- naive time-point AUC reproducing Figure 6A (no IPCW) ---\n")
naive_res <- list()
for (yr in c(1, 3, 5)) {
  r <- naive_auc(tc$t_yr, tc$OS_status, tc$score, yr)
  naive_res[[as.character(yr)]] <- r
  cat(sprintf("    %d-year: AUC = %.3f   (n = %d, events %s)\n", yr, r$auc, r$n,
              ifelse(is.na(r$npos), "NA", r$npos)))
}

# ---------- 3. proper time-dependent AUC ----------
cat("\n  --- time-dependent AUC (IPCW, timeROC) ---\n")
td_res <- NULL
if (requireNamespace("timeROC", quietly = TRUE)) {
  tr <- timeROC::timeROC(T = tc$t_yr, delta = tc$OS_status,
                         marker = tc$score, cause = 1,
                         times = c(1, 3, 5), iid = TRUE)
  cat(sprintf("    AUC(t=1) = %.4f  (SE %.4f)\n", tr$AUC[1], tr$inference$vect_sd_1[1]))
  cat(sprintf("    AUC(t=3) = %.4f  (SE %.4f)\n", tr$AUC[2], tr$inference$vect_sd_1[2]))
  cat(sprintf("    AUC(t=5) = %.4f  (SE %.4f)\n", tr$AUC[3], tr$inference$vect_sd_1[3]))
  td_res <- tr$AUC
} else {
  cat("    timeROC not installed; skipped\n")
}

# ---------- 4. GSE30929 ----------
cat("\n==================== GSE30929 (DFS) ====================\n")
g <- readRDS(file.path(Sys.getenv("LPS_DATA_ROOT", "."), "2", "raw", "bulk", "GSE30929_clinical_all.rds"))
cat("total samples =", nrow(g), "  subtypes:", paste(names(table(g$subtype)), table(g$subtype), sep = "=", collapse = " "), "\n")
cat("median follow-up (months) =", round(median(g$OS_time), 1), " max =", round(max(g$OS_time), 1),
    " events =", sum(g$OS_status), "\n")

c_g_all <- harrell(g$OS_time, g$OS_status, g$LipidScore, "GSE30929 full cohort DFS")
gd <- g[g$subtype == "dedifferentiated", , drop = FALSE]
cat("  DDLPS subset n =", nrow(gd), " events =", sum(gd$OS_status), "\n")
c_g_dd <- harrell(gd$OS_time, gd$OS_status, gd$LipidScore, "GSE30929 DDLPS DFS")

cat("\n==================== summary table ====================\n")
cat(sprintf("%-30s %-12s %-12s %-12s\n", "cohort", "manuscript", "true Harrell C", "naive 1yr AUC"))
cat(sprintf("%-30s %-12s %-12.4f %-12s\n", "TCGA-SARC (OS, n=50)", "0.720",
            c_tcga, sprintf("%.3f", naive_res[["1"]]$auc)))
cat(sprintf("%-30s %-12s %-12.4f %-12s\n", "GSE30929 all (DFS, n=140)", "0.629", c_g_all, "-"))
cat(sprintf("%-30s %-12s %-12.4f %-12s\n", "GSE30929 DDLPS (DFS, n=40)", "0.580", c_g_dd, "-"))
if (!is.null(td_res)) {
  cat(sprintf("\nmanuscript 1/3/5-year AUC (0.72 / 0.68 / 0.65)\n  naive reproduction: %.3f / %.3f / %.3f\n  proper IPCW: %.4f / %.4f / %.4f\n",
              naive_res[["1"]]$auc, naive_res[["3"]]$auc, naive_res[["5"]]$auc,
              td_res[1], td_res[2], td_res[3]))
}

# ---------- 5. write to disk ----------
out <- data.frame(
  cohort = c("TCGA-SARC_OS", "GSE30929_DFS", "GSE30929_DDLPS_DFS"),
  n = c(nrow(tc), nrow(g), nrow(gd)),
  events = c(sum(tc$OS_status), sum(g$OS_status), sum(gd$OS_status)),
  manuscript_value = c(0.720, 0.629, 0.580),
  harrell_C = c(c_tcga, c_g_all, c_g_dd)
)
write.csv(out, file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work", "s4_cindex.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
td <- data.frame(horizon_yr = c(1, 3, 5),
                 naive_auc = c(naive_res[["1"]]$auc, naive_res[["3"]]$auc, naive_res[["5"]]$auc),
                 ipcw_auc = if (is.null(td_res)) NA else as.numeric(td_res))
write.csv(td, file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work", "s4_auc_tcga.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
cat("\nwrote s4_cindex.csv / s4_auc_tcga.csv\nDONE\n")
