# S22 · Post-D18: Recalculating TCGA-SARC’s Harrell C with A-score (average of 6-gene z-scores)
# Control: Also output Harrell C under C score (02_feature_scores.csv) to confirm the difference between A and C
suppressWarnings(suppressMessages({
  library(survival)
}))
setwd(file.path(Sys.getenv("LPS_DATA_ROOT", "."), "1"))
set.seed(20260917)

sink(file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work", "s22_harrell_A_out.txt"))

# ---- Read A Score (TCGA_Score.csv) ----
a <- read.csv("data/raw/TCGA_Score.csv", stringsAsFactors = FALSE)
rownames(a) <- a$Sample
cat("Number of A scoring samples:", nrow(a), "\n")

# ---- Read the C score (02_feature_scores.csv) for comparison ----
cdf <- read.csv("data/results/02_feature_scores.csv", row.names = 1, check.names = FALSE)
cat("Number of C-scored samples:", nrow(cdf), "\n")

# ---- Study clinical ----
clin <- read.csv("data/results/03_clinical_outcomes.csv", stringsAsFactors = FALSE)
rownames(clin) <- clin$Sample_ID
tc <- clin[clin$Cohort == "TCGA", , drop = FALSE]
tc <- tc[!is.na(tc$OS_time) & !is.na(tc$OS_status), , drop = FALSE]
cat("TCGA clinical sample number:", nrow(tc), "event:", sum(tc$OS_status), "\n")

# ---- Alignment A score ----
common_a <- intersect(rownames(tc), rownames(a))
cat("A and the number of clinically aligned samples:", length(common_a), "\n")
tc$score_A <- a[rownames(tc), "Score"]
# Align C score
tc$score_C <- cdf[rownames(tc), "Lipid_Metabolism_Score"]
tc$t_yr <- tc$OS_time / 365

# Remove samples with NA score
tcA <- tc[!is.na(tc$score_A), , drop = FALSE]
tcC <- tc[!is.na(tc$score_C), , drop = FALSE]
cat("A benchmark is available n =", nrow(tcA), "event =", sum(tcA$OS_status), "\n")
cat("C benchmark available n =", nrow(tcC), "event =", sum(tcC$OS_status), "\n")

harrell <- function(t, e, s, label) {
  fit <- survConcordance(Surv(t, e) ~ s)
  cval <- fit$concordance
  se <- tryCatch({
    cf <- concordance(Surv(t, e) ~ s)
    sqrt(cf$var)
  }, error = function(e) NA_real_)
  cat(sprintf("  %-28s C = %.4f  (SE %.4f, 95%%CI %.3f-%.3f)\n",
              label, cval, se, cval - 1.96 * se, cval + 1.96 * se))
  invisible(c(cval = cval, se = se))
}

cat("\n==================== Harrell C (after D18, A benchmark) ====================\n")
rA <- harrell(tcA$t_yr, tcA$OS_status, tcA$score_A, "TCGA-SARC OS (A score)")
cat("\n==================== Control: score C ====================\n")
rC <- harrell(tcC$t_yr, tcC$OS_status, tcC$score_C, "TCGA-SARC OS (C score)")

# Confirmation of risk direction (for reverse agreement, see statistical rule 1)
cat("\n==================== Direction check ====================\n")
# High score vs low score: C-index > 0.5 means that the risk of high score is higher (if the score is larger, the OS will be shorter)
m <- median(tcA$score_A)
hi <- tcA$score_A > m
km_hi <- survfit(Surv(t_yr, OS_status) ~ 1, data = tcA[hi, ])
km_lo <- survfit(Surv(t_yr, OS_status) ~ 1, data = tcA[!hi, ])
cat("KM by median A score (high score vs low score), median OS:",
    ifelse(is.null(summary(km_hi)$table["median"]), "NA", round(summary(km_hi)$table["median"], 2)),
    " vs ",
    ifelse(is.null(summary(km_lo)$table["median"]), "NA", round(summary(km_lo)$table["median"], 2)),
    " years\n")

# write output
out <- data.frame(
  score_basis = c("A", "C"),
  n = c(nrow(tcA), nrow(tcC)),
  events = c(sum(tcA$OS_status), sum(tcC$OS_status)),
  harrell_C = c(rA["cval"], rC["cval"]),
  se = c(rA["se"], rC["se"])
)
write.csv(out, file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work", "s22_harrell_A.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
cat("\nwritten s22_harrell_A.csv\n")
sink()
cat("DONE\n")
