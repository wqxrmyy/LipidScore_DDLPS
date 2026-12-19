# s149 -- multi-endpoint effect sizes in TCGA-SARC DDLPS
# Upstream: s148 (exploration confirmed RFS n=50 complete, DSS n=47)
# Purpose: quantify the gain from adding an endpoint, a lever with zero new-data cost. The manuscript reports OS only (n=50, ev=23).
# Convention: strictly as in S4 --
#   Harrell C : survival::concordance(Surv(time,status) ~ score), risk convention (high score = high risk; C>0.5 means concordant with the narrative)
#   HR        : coxph(Surv(time,status) ~ score_z), score scaled by SD -> "per-SD HR"
#   all univariate, unadjusted (as in the manuscript, section 3.4)
# Idempotent: all outputs overwritten.
# Date: 2026-09-25

suppressMessages(library(survival))

base   <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "1", "data")
outdir <- file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work", "s148_out")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

clin <- read.csv(file.path(base, "raw/TCGA_clinical_real.csv"),
                 fileEncoding = "UTF-8-BOM", check.names = FALSE)
sc   <- read.csv(file.path(base, "raw/TCGA_Score.csv"),
                 fileEncoding = "UTF-8-BOM", check.names = FALSE)

clin$key <- substr(clin$barcode, 1, 12)
sc$key   <- substr(sc$Sample, 1, 12)
sc_agg   <- aggregate(Score ~ key, data = sc, FUN = mean)
m        <- merge(clin, sc_agg, by = "key", all = FALSE)

# ---- endpoint construction -------------------------------------------------
# OS : native OS_time / OS_status (0,1)
# DSS: disease-specific death; TCGA has no separate DSS time column, so OS time + DSS status (standard practice)
# RFS: native paper_RFS.days / paper_RFS.status (Relapse, Non-Relapse)
# NTE: new tumour event paper_days.to.new.tumor.event / paper_new.tumor.event.dx.indicator
#      -> event-free cases need follow-up time for censoring; the definition is weak, for reference only and not part of the primary readout

m$dss_status <- suppressWarnings(as.numeric(as.character(m$paper_DSS.status)))
m$rfs_status <- ifelse(m$paper_RFS.status == "Relapse", 1,
                ifelse(m$paper_RFS.status == "Non-Relapse", 0, NA))
m$nte_status <- ifelse(m$paper_new.tumor.event.dx.indicator == "YES", 1,
                ifelse(m$paper_new.tumor.event.dx.indicator == "NO", 0, NA))
# NTE censoring time: use OS follow-up time
m$nte_time   <- ifelse(is.na(m$paper_days.to.new.tumor.event), m$OS_time,
                       m$paper_days.to.new.tumor.event)

cat("== DSS status values ==\n"); print(table(m$paper_DSS.status, useNA = "ifany"))
cat("\n== RFS status values ==\n"); print(table(m$paper_RFS.status, useNA = "ifany"))

run_ep <- function(label, time, status) {
  ok <- !is.na(time) & !is.na(status) & time > 0
  n  <- sum(ok); ev <- sum(status[ok] == 1)
  S  <- Surv(time[ok], status[ok])
  s  <- m$Score[ok]
  sz <- (s - mean(s)) / sd(s)

  cx  <- coxph(S ~ sz)
  sm  <- summary(cx)
  # reverse = TRUE -> risk convention (high score = high risk); as the benchmark convention of the S4 document
  cc  <- concordance(S ~ s, reverse = TRUE)
  HR  <- sm$conf.int[1, 1]; lo <- sm$conf.int[1, 3]; hi <- sm$conf.int[1, 4]
  pv  <- sm$coef[1, 5]
  C   <- cc$concordance
  Cse <- sqrt(cc$var)

  # log-rank (median split) as supporting evidence of direction
  grp <- ifelse(s > median(s), "High", "Low")
  lr  <- survdiff(S ~ grp)
  lrp <- 1 - pchisq(lr$chisq, df = 1)

  data.frame(
    endpoint = label, n = n, events = ev,
    HR_perSD = round(HR, 3),
    CI_low = round(lo, 3), CI_high = round(hi, 3),
    P_cox = signif(pv, 3),
    C_index = round(C, 3),
    C_CI_low = round(C - 1.96 * Cse, 3), C_CI_high = round(C + 1.96 * Cse, 3),
    dir_consistent = ifelse(C > 0.5, "YES(higher score = worse)", "NO"),
    P_logrank_mediansplit = signif(lrp, 3),
    stringsAsFactors = FALSE
  )
}

res <- rbind(
  run_ep("OS",  m$OS_time,        m$OS_status),
  run_ep("DSS", m$OS_time,        m$dss_status),
  run_ep("RFS", m$paper_RFS.days, m$rfs_status),
  run_ep("NTE", m$nte_time,       m$nte_status)
)

cat("\n== results (risk convention: C>0.5 = high score -> poorer prognosis, as in the manuscript) ==\n")
print(res, row.names = FALSE)

write.csv(res, file.path(outdir, "s149_tcga_endpoints.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

# Median survival (reported only; used in the narrative)
cat("\n== median survival (months, by score median split) ==\n")
for (ep in list(list("OS", m$OS_time, m$OS_status),
                list("RFS", m$paper_RFS.days, m$rfs_status))) {
  lab <- ep[[1]]; tt <- ep[[2]]; ss <- ep[[3]]
  ok <- !is.na(tt) & !is.na(ss) & tt > 0
  grp <- ifelse(m$Score[ok] > median(m$Score[ok]), "High", "Low")
  f <- survfit(Surv(tt[ok], ss[ok]) ~ grp)
  print(f)
}

cat("\n[OK] s149 done\n")
