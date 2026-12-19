# s148 -- endpoint-availability exploration in TCGA-SARC DDLPS
# Purpose: the manuscript uses OS only (n=50, ev=23). This script checks whether DSS / RFS are also available for the same 50 cases,
#       and if so, whether adding an endpoint is a zero-new-data-cost lever; its effect size is measured before judging its value.
# Convention: as in S4 -- Harrell C under the risk convention (high score = high risk), survival::concordance(Surv ~ score)
# Idempotent: all outputs are overwritten.
# Date: 2026-09-25

suppressMessages(library(survival))

base <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "1", "data")
outdir <- file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work", "s148_out")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

clin <- read.csv(file.path(base, "raw/TCGA_clinical_real.csv"),
                 fileEncoding = "UTF-8-BOM", check.names = FALSE)
sc <- read.csv(file.path(base, "raw/TCGA_Score.csv"),
               fileEncoding = "UTF-8-BOM", check.names = FALSE)

cat("== load ==\n")
cat("clin rows =", nrow(clin), " score rows =", nrow(sc), "\n\n")

cat("== candidate endpoint column availability (non-NA count) ==\n")
cand <- c("barcode", "OS_time", "OS_status", "days_to_death", "days_to_last_follow_up",
          "paper_OS.days", "paper_OS.status", "paper_DSS.status",
          "paper_RFS.status", "paper_RFS.days",
          "paper_new.tumor.event.dx.indicator", "paper_days.to.new.tumor.event",
          "paper_local.recurrence", "paper_local.recurrence.days",
          "paper_distant.recurrence", "paper_distant.recurrence.days",
          "paper_tumor.status", "paper_treatment.outcome.at.tcga.followup")
for (c in cand) {
  if (!c %in% names(clin)) { cat(sprintf("%-44s MISSING COL\n", c)); next }
  v <- clin[[c]]
  ne <- sum(!is.na(v) & as.character(v) != "")
  u <- paste(head(unique(as.character(v[!is.na(v) & as.character(v) != ""])), 5), collapse = "|")
  cat(sprintf("%-44s nonNA=%3d  nuniq=%3d  eg=[%s]\n", c, ne, length(unique(v)), u))
}

cat("\n== merge-key check between score and clinical ==\n")
cat("score Sample eg  :", head(sc$Sample, 2), "\n")
cat("clin barcode eg  :", head(clin$barcode, 2), "\n")
key_s <- substr(sc$Sample, 1, 12)
key_c <- substr(clin$barcode, 1, 12)
cat("score unique patients =", length(unique(key_s)), " clin unique patients =", length(unique(key_c)), "\n")
cat("intersection patients =", length(intersect(key_s, key_c)), "\n")
cat("clinical-only =", length(setdiff(key_c, key_s)), "\n")

cat("\n== OS baseline check (should match the manuscript: ev=23, n=50) ==\n")
clin$key <- key_c
sc$key <- key_s
sc_agg <- aggregate(Score ~ key, data = sc, FUN = mean)
m <- merge(clin, sc_agg, by = "key", all = FALSE)
cat("merged n =", nrow(m), "\n")
ok <- !is.na(m$OS_time) & !is.na(m$OS_status)
cat("OS available n =", sum(ok), " events =", sum(m$OS_status[ok] == 1), "\n")

sink(file.path(outdir, "s148_probe.txt"))
cat("clin rows =", nrow(clin), "score rows =", nrow(sc), "\n")
cat("merged n =", nrow(m), " OS n =", sum(ok), " ev =", sum(m$OS_status[ok] == 1), "\n")
sink()
cat("\n[OK] probe written\n")
