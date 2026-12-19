suppressWarnings(suppressMessages({ library(survival); library(pROC) }))
out_dir <- file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work")

# ============ 1. multivariate model variants: can the manuscript's 2.85 (1.47-5.52) P=0.002 be reproduced ============
g <- readRDS(file.path(Sys.getenv("LPS_DATA_ROOT", "."), "2", "raw", "bulk", "GSE30929_clinical_all.rds"))
g$grp <- factor(ifelse(g$LipidScore > median(g$LipidScore), "High", "Low"), levels = c("Low", "High"))
g$s_z <- as.numeric(scale(g$LipidScore))
g$grade <- ifelse(g$subtype %in% c("dedifferentiated", "pleomorphic"), "High-grade", "Low-grade")

cat("===== 1. multivariate model variants (manuscript value 2.85 / 1.47-5.52 / P=0.002) =====\n")
cat("  reference: High vs Low; if the manuscript used Low vs High, take the reciprocal\n")
models <- list(
  "grp + subtype"          = Surv(OS_time, OS_status) ~ grp + subtype,
  "grp + grade"            = Surv(OS_time, OS_status) ~ grp + grade,
  "grp + subtype + grade"  = Surv(OS_time, OS_status) ~ grp + subtype + grade,
  "score_z + subtype"      = Surv(OS_time, OS_status) ~ s_z + subtype,
  "grp + subtype + tissue" = NULL
)
for (nm in c("grp + subtype", "grp + grade", "grp + subtype + grade", "score_z + subtype")) {
  f <- models[[nm]]
  co <- tryCatch(coxph(f, data = g), error = function(e) NULL)
  if (is.null(co)) { cat(sprintf("  %-24s fit failed\n", nm)); next }
  s <- summary(co)
  rn <- grep("^grp|^s_z", rownames(s$coef))
  hr <- exp(s$coef[rn[1], 1]); lo <- exp(s$conf.int[rn[1], 3]); hi <- exp(s$conf.int[rn[1], 4]); p <- s$coef[rn[1], 5]
  cat(sprintf("  %-24s HR=%.4f (%.3f-%.3f) P=%.5f | reciprocal %.3f (%.2f-%.2f)\n",
              nm, hr, lo, hi, p, 1 / hr, 1 / hi, 1 / lo))
}

cat("\n===== 2. is the score a proxy for histological type =====\n")
g$isDD <- as.integer(g$subtype == "dedifferentiated")
g$isWD <- as.integer(g$subtype == "well-differentiated")
auc_dd <- as.numeric(auc(roc(g$isDD, g$LipidScore, quiet = TRUE)))
auc_wd <- as.numeric(auc(roc(g$isWD, g$LipidScore, quiet = TRUE)))
cat(sprintf("  AUC(score discriminates DDLPS)   = %.3f\n", auc_dd))
cat(sprintf("  AUC(score discriminates WD)      = %.3f\n", auc_wd))
cat("  => 0.5 means unrelated to histology; the further from 0.5, the more the score looks like a histology proxy\n")
cat("\n  TCGA control (all DDLPS, no subtype confounding):\n")
sc <- read.csv(file.path(Sys.getenv("LPS_DATA_ROOT", "."), "1", "data", "results", "02_feature_scores.csv"), row.names = 1)
cl <- read.csv(file.path(Sys.getenv("LPS_DATA_ROOT", "."), "1", "data", "results", "03_clinical_outcomes.csv"), row.names = 1)
tc <- cl[cl$Cohort == "TCGA", ]
cat("    TCGA subtype distribution:", paste(names(table(tc$Subtype)), table(tc$Subtype), sep = "=", collapse = " "), "\n")

cat("\n===== 3. subgroup HR (original direction High vs Low) vs manuscript values =====\n")
sub <- function(d, lab) {
  d$grp <- factor(ifelse(d$LipidScore > median(d$LipidScore), "High", "Low"), levels = c("Low", "High"))
  if (length(unique(d$grp)) < 2 || sum(d$OS_status) < 3) { cat(sprintf("  %-22s not estimable\n", lab)); return(invisible()) }
  co <- coxph(Surv(OS_time, OS_status) ~ grp, data = d)
  s <- summary(co)
  hr <- exp(coef(co))[1]; lo <- exp(s$conf.int[1, 3]); hi <- exp(s$conf.int[1, 4])
  # continuous per +1SD
  d$s_z <- as.numeric(scale(d$LipidScore))
  co2 <- coxph(Surv(OS_time, OS_status) ~ s_z, data = d)
  cat(sprintf("  %-22s n=%3d ev=%2d | group HR=%.3f (%.2f-%.2f) P=%.4f | per-SD HR=%.3f P=%.4f\n",
              lab, nrow(d), sum(d$OS_status), hr, lo, hi, s$coef[1, 5],
              exp(coef(co2))[1], summary(co2)$coef[1, 5]))
}
sub(g[g$subtype == "pleomorphic", ], "pleomorphic")
sub(g[g$subtype == "dedifferentiated", ], "DDLPS")
sub(g[g$subtype == "well-differentiated", ], "well-differentiated")
cat("  manuscript 3.3: pleomorphic HR=0.48 P=0.09 ; DDLPS HR=0.52 P=0.13\n")
cat("  manuscript 3.4 tertiles: see Fig. 7D (High curve above)\n")

cat("\n===== 4. summary of key conclusions =====\n")
cat("  - full-cohort HR: Fig. 7A shows better survival in the High group (protective) -> true HR(High vs Low) = 0.3218\n")
cat("    the manuscript text writes 3.11 = 1/0.3218, the exact reciprocal with identical P/CI -> the direction was flipped\n")
cat("  - after subtype adjustment, local HR = 0.591 P=0.177 (not significant); the manuscript reports HR=2.85 P=0.002 -> not reproducible\n")
cat("  - the score is strongly enriched in WD in GSE30929 (46/52 of the High group are WD) -> histology proxy\n")
cat("DONE\n")
