## =============================================================================
## S33 · Fig6 6F: Score A x CD36 four-layer KM + multifactor (Q6' = 4 layers, no new model)
##  ---------------------------------------------------------------------------
## Basis: D26 § 1 Q6'; LIM-P3-001 (n=50/event 23, no new RSF+LASSO model will be built)
## Input: TCGA_Score.csv / TCGA_clinical_real.csv / TCGA_LPS_real_log2cpm.rds
## Gene: ENSG location (verified) RICTOR=ENSG00000133030 CD36=ENSG00000135218
## Output: _work/s33_6f_*.csv / s33_6f_report.txt / fig6_data/km_*.pdf|png
## Note: ★ CD36 single variable has nothing to do with OS (P=0.456, see D26 §4.5) → Whether there is a difference in CD36 dimensions must be measured
## =============================================================================
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({ library(survival); library(survminer) })

Root <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "1")
W <- file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work")
FIG <- file.path(W, "p5_figures/fig6_data"); dir.create(FIG, showWarnings = FALSE)
LOG <- file.path(W, "s33_6f_report.txt"); if (file.exists(LOG)) file.remove(LOG)
A <- function(...) { s <- paste0(...); cat(s, "\n", sep = ""); cat(s, "\n", sep = "", file = LOG, append = TRUE) }

A("===============================================================================")
A("S33 6F Rated A x CD36 Quad Ply KM (Q6'=4 ply)", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
A("===============================================================================")

sc <- read.csv(file.path(Root, "data/raw/TCGA_Score.csv"))
cl <- read.csv(file.path(Root, "data/raw/TCGA_clinical_real.csv"), check.names = FALSE)
x  <- readRDS(file.path(Root, "data/raw/TCGA_LPS_real_log2cpm.rds"))
rn <- sub("\\..*$", "", rownames(x))
ENS <- c(RICTOR = "ENSG00000133030", CD36 = "ENSG00000135218", MTOR = "ENSG00000198793")
stopifnot(all(ENS %in% rn))
E <- as.data.frame(t(x[match(ENS, rn), , drop = FALSE])); colnames(E) <- names(ENS)
E$Sample <- rownames(E)

df <- merge(sc, E, by = "Sample")
df <- merge(df, cl[, c("barcode", "OS_time", "OS_status", "paper_purity", "paper_CN.cluster")],
            by.x = "Sample", by.y = "barcode")
df <- df[!is.na(df$OS_time) & df$OS_time > 0 & !is.na(df$OS_status), ]
A("n = ", nrow(df), "event =", sum(df$OS_status == 1))
A("")

## --------------------------------------------------------------------- Layered convention
A("-- Grouping rule (median split; RICTOR/MTOR checked for imbalance caused by ties) --")
med <- function(v) median(v)
for (v in c("Score", "CD36", "RICTOR", "MTOR")) {
  n_gt <- sum(df[[v]] > med(df[[v]])); n_le <- sum(df[[v]] <= med(df[[v]]))
  A(sprintf("  %-8s median=%.4f  > median: %2d   <= median: %2d %s", v, med(df[[v]]), n_gt, n_le,
            if (abs(n_gt - n_le) > 2) "★ Juxtaposition leads to imbalance" else ""))
}
A("")

df$S <- ifelse(df$Score  > med(df$Score),  "Score_high", "Score_low")
df$C <- ifelse(df$CD36   > med(df$CD36),   "CD36_high",  "CD36_low")
df$R <- ifelse(df$RICTOR > med(df$RICTOR), "RICTOR_high","RICTOR_low")
df$S <- factor(df$S, levels = c("Score_low", "Score_high"))
df$C <- factor(df$C, levels = c("CD36_low", "CD36_high"))
df$R <- factor(df$R, levels = c("RICTOR_low", "RICTOR_high"))

## --------------------------------------------------------------- KM Tools
km_tab <- function(g, lab, tag) {
  A(sprintf("---- %s ----", lab))
  f <- as.formula(paste("Surv(OS_time, OS_status) ~", g))
  fit <- survfit(f, data = df)
  st <- summary(fit)$table          # Row names are in the form "S=Score_low"; columns include records/events/median
  if (is.null(dim(st))) st <- t(as.matrix(st))
  med_os <- as.numeric(st[, "median"])
  tab <- data.frame(stratum = sub("^[^=]*=", "", rownames(st)),
                    n = as.integer(st[, "records"]),
                    events = as.integer(st[, "events"]),
                    median_OS = round(med_os, 1), row.names = NULL)
  print(tab, row.names = FALSE); A(paste(capture.output(print(tab, row.names = FALSE)), collapse = "\n"))
  lr <- survdiff(f, data = df)
  pv <- 1 - pchisq(lr$chisq, length(lr$n) - 1)
  A(sprintf("  log-rank chisq = %.3f  df = %d  P = %.4g", lr$chisq, length(lr$n) - 1, pv))
  A("")
  list(tab = tab, p = pv, chisq = lr$chisq)
}

A("===============================================================================")
A("-- [1] Baseline: Score A 2-tier (used in current manuscript) --")
A("===============================================================================")
r2 <- km_tab("S", "Score A (2 strata)", "s2")

A("===============================================================================")
A("-- [2] ★ primary analysis: Score A x CD36 four layers (Q6' decision) --")
A("===============================================================================")
df$SC <- factor(paste(df$S, df$C, sep = " | "),
                levels = c("Score_low | CD36_low", "Score_low | CD36_high",
                           "Score_high | CD36_low", "Score_high | CD36_high"))
r4 <- km_tab("SC", "Score A x CD36 (4 strata)", "s4")

A("===============================================================================")
A("-- [3] Control (not significant due to CD36 univariate): Score A x RICTOR Four Tiers --")
A("===============================================================================")
df$SR <- factor(paste(df$S, df$R, sep = " | "),
                levels = c("Score_low | RICTOR_low", "Score_low | RICTOR_high",
                           "Score_high | RICTOR_low", "Score_high | RICTOR_high"))
r4b <- km_tab("SR", "Score A x RICTOR (4 strata)", "s4b")

A("===============================================================================")
A("-- [4] Multifactor Cox (continuous variable; QR check) --")
A("===============================================================================")
z <- function(v) as.numeric(scale(v))
for (vars in list(c("Score"), c("Score", "CD36"), c("Score", "RICTOR"), c("Score", "CD36", "RICTOR"))) {
  d <- df
  for (v in vars) d[[paste0("z_", v)]] <- z(d[[v]])
  fs <- paste("Surv(OS_time, OS_status) ~", paste(paste0("z_", vars), collapse = " + "))
  fit <- coxph(as.formula(fs), data = d)
  A(sprintf("  %s", fs))
  s <- summary(fit)
  for (i in seq_len(nrow(s$conf.int))) {
    A(sprintf("    %-12s HR=%.3f  95%%CI [%.3f, %.3f]  P=%.4g",
              rownames(s$conf.int)[i], s$conf.int[i, 1], s$conf.int[i, 3], s$conf.int[i, 4], s$coefficients[i, 5]))
  }
  A(sprintf("    (n=%d, events=%d, C-index=%.4f, LR test P=%.4g)",
            fit$n, fit$nevent, unname(s$concordance[1]), s$logtest["pvalue"]))
  A("")
}

A("===============================================================================")
A("-- [5] ★ Power of the four-layer stratification (n / events per cell) and minimum-cell assessment --")
A("===============================================================================")
for (g in c("SC", "SR")) {
  t <- table(df[[g]], df$OS_status)
  nn <- tapply(df$OS_status, df[[g]], length); ev <- tapply(df$OS_status, df[[g]], sum)
  A(sprintf("[%s] minimum n = %d, minimum event = %d -> %s", g, min(nn), min(ev),
            if (min(ev) < 5) "★ Power is tight; annotate n/events per cell in the figure" else "OK"))
}
A("")

## ------------------------------------------------------------------------ Publish the picture
A("-- [6] Publish pictures (KM; digital version will be published first, the style will be unified with the Fig5 theme) --")
mk <- function(g, lab, fn, cols) {
  f <- as.formula(paste("Surv(OS_time, OS_status) ~", g))
  fit <- survfit(f, data = df)
  ## ★ survminer will backtrack fit$call$formula; building fit with symbol f in the function will lose references → explicit backfilling
  fit$call$formula <- f
  fit$call$data <- quote(df)
  nl <- length(fit$strata)
  if (length(cols) < nl) cols <- rep(cols, length.out = nl)
  p <- ggsurvplot(fit, data = df, pval = TRUE, risk.table = TRUE, conf.int = FALSE,
                  palette = cols[seq_len(nl)],
                  legend.title = "", legend.labs = sub(".*=", "", names(fit$strata)),
                  xlab = "Time (days)", ylab = "Overall survival", censor.size = 2,
                  ggtheme = theme_classic(base_size = 7), tables.height = 0.28,
                  fontsize = 2.8)
  pdf(file.path(FIG, paste0(fn, ".pdf")), width = 2.6, height = 2.7)
  print(p, newpage = FALSE); dev.off()
  png(file.path(FIG, paste0(fn, ".png")), width = 2.6, height = 2.7, units = "in", res = 300)
  print(p, newpage = FALSE); dev.off()
  A("  ", fn, " written (.pdf/.png)")
}
mk("S",  "Score A (2)", "km_score2", c("#2C6E9B", "#B00000"))
mk("SC", "Score x CD36 (4)", "km_score_cd36_4", c("#2C6E9B", "#7FB3D5", "#E08A7A", "#B00000"))
mk("SR", "Score x RICTOR (4)", "km_score_rictor_4", c("#2C6E9B", "#7FB3D5", "#E08A7A", "#B00000"))
A("")

## --------------------------------------------------------------------- Export
write.csv(r2$tab, file.path(W, "s33_6f_km_2strata.csv"), row.names = FALSE)
write.csv(r4$tab, file.path(W, "s33_6f_km_score_cd36_4.csv"), row.names = FALSE)
write.csv(r4b$tab, file.path(W, "s33_6f_km_score_rictor_4.csv"), row.names = FALSE)
write.csv(df[, c("Sample", "Score", "CD36", "RICTOR", "MTOR", "S", "C", "R", "SC", "SR",
                 "OS_time", "OS_status", "paper_purity", "paper_CN.cluster")],
          file.path(W, "s33_6f_data.csv"), row.names = FALSE)
A("Writing s33_6f_km_*.csv / s33_6f_data.csv")
A("")
A(sprintf("★ Summary: 2 layers P=%.3g | 4 layers (S x CD36) P=%.3g | 4 layers (S x RICTOR) P=%.3g",
          r2$p, r4$p, r4b$p))
A("DONE_S33_6F")
