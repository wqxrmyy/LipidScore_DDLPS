# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. This script was written as s565_fig5.R and drew
# "Figure 5" until 2026-11-27, when the six main figures were renumbered
# into first-appearance order (PI ruling; project log s584). Panel letters and
# artwork did not change -- only the figure number did.
# Paths: results/ under LPS_DATA_ROOT; figures written to out/ under LPS_FIG_ROOT.
# ---------------------------------------------------------------------------
# Figure 4 - "the score follows copy-number context, not 12q dosage" (6 panels)
# R4: "in adipocyte-poor tumours the same score tracks copy-number context, and
#      not 12q dosage"
#   A  score by copy-number cluster (2/3/6), shared y with B
#   B  score vs 12q13-15 dosage, coloured by cluster, flat overall (r = -0.090)
#   C  forest of partial correlations: adjustment never attenuates the association
#   D  the same dosage relation inside each cluster: +0.036 / -0.178 / +0.880.
#      Within-cluster slopes disagree in sign and none reaches significance; the
#      apparent aggregate trend is carried by which cluster a tumour falls into,
#      not by how much 12q it carries.  Cluster 6 has n = 4 and is labelled as such.
#   E  the same association against copy-number variables that need no cluster
#      label: cancer DNA fraction, subclonal genome fraction and CIN index all
#      travel with the score, while ploidy and 12q dosage do not.  Restored from
#      S1 Text 2.3 (v) of the PLOS SI at PI request, 2026-11-26.
#   F  the cluster association under resampling: leave one sample out (50 fits)
#      and drop one whole cluster at a time.  Restored from S1 Text 2.3 (i)-(iv).
# Inputs   : results/gate_tcga.csv (score, cn, purity, grade, mitotic, adip_mark)
#            results/fig4_12q_dosage.csv (score, cn_12q, cn)
#            results/TCGA_clinical_real.csv (panel E; paper_* CN variables)
# Outputs  : out/fig4.pdf|png, fig4_forest.csv

# Convention: theme matches code_archive_20260925/01_figures/utils/themes.R
#            (axis.text 7 pt, axis.title 8 pt, bold 8 pt title, no grid).
# Guard: the five partial correlations are RECOMPUTED here with the same pcor()
#        used in s513, then asserted against the ledger in gate_results_20261125.md
#        -- the figure cannot silently drift from the text.

suppressMessages({
  library(data.table); library(ggplot2); library(patchwork)
})

IN   <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "results")
OUTD <- file.path(Sys.getenv("LPS_FIG_ROOT", "."), "out")
dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(OUTD))

d  <- fread(file.path(IN, "gate_tcga.csv"))
q  <- fread(file.path(IN, "fig4_12q_dosage.csv"))
cl <- fread(file.path(IN, "TCGA_clinical_real.csv"))
cl <- cl[match(d$sample, barcode)]
stopifnot(identical(cl$barcode, d$sample))

# ---------------------------------------------------------------- helpers ----
pcor <- function(x, y, Z) {
  Z <- as.matrix(Z); ok <- is.finite(x) & is.finite(y) & rowSums(!is.finite(Z)) == 0
  x <- x[ok]; y <- y[ok]; Z <- Z[ok, , drop = FALSE]
  A <- cbind(1, Z)
  rx <- resid(lm(x ~ A - 1)); ry <- resid(lm(y ~ A - 1))
  n <- length(x); k <- ncol(Z); df <- n - k - 2
  r <- cor(rx, ry); t <- r * sqrt(df / (1 - r * r))
  list(r = r, p = 2 * pt(-abs(t), df), n = n, df = df)
}
# Fisher-z interval on the residual degrees of freedom
# NB: cor.test()$parameter is NAMED ("df"), which would propagate into the
#     vector names and break b[["lo"]] -- unname() both numbers.
ci <- function(r, df, a = 0.05) {
  df <- unname(df)
  se <- 1 / sqrt(df - 1); z <- atanh(unname(r)); h <- qnorm(1 - a / 2) * se
  c(lo = tanh(z - h), hi = tanh(z + h))
}

# ------------------------------------------------------- C: forest numbers ----
MODELS <- list(
  list(lab = "unadjusted",                                  covs = character(0)),
  list(lab = "+ purity",                                    covs = "purity"),
  list(lab = "+ purity, grade, mitotic",                    covs = c("purity", "grade", "mitotic")),
  list(lab = "+ adipocyte marker panel",                    covs = "adip_mark"),
  list(lab = "+ purity, grade, mitotic, marker",            covs = c("purity", "grade", "mitotic", "adip_mark"))
)
fr <- rbindlist(lapply(MODELS, function(m) {
  if (!length(m$covs)) {
    ok <- is.finite(d$score) & is.finite(d$cn)
    ct <- cor.test(d$score[ok], d$cn[ok])
    r <- unname(ct$estimate); p <- ct$p.value; df <- ct$parameter
  } else {
    o <- pcor(d$score, d$cn, as.data.frame(d)[, m$covs, drop = FALSE])
    r <- o$r; p <- o$p; df <- o$df
  }
  b <- ci(r, df)
  data.table(model = m$lab, r = r, lo = b[["lo"]], hi = b[["hi"]], p = p, df = df)
}))
fr[, model := factor(model, levels = rev(model))]

# ledger check (gate_results_20261125.md section 2)
LEDGER <- c(0.535, 0.629, 0.615, 0.538, 0.615)
stopifnot(max(abs(fr$r - LEDGER)) < 0.002)
fwrite(fr, file.path(OUTD, "fig4_forest.csv"))
cat("forest recomputed, max |diff| vs ledger =", round(max(abs(fr$r - LEDGER)), 5), "\n")
print(fr[, .(model, r = round(r, 3), lo = round(lo, 3), hi = round(hi, 3),
            p = signif(p, 2), df)])

# ------------------------------------------------------------- shared y ------
# Shared score axis for every panel that plots the score, fixed by Fig 2 (B/C)
# so that the same 50 TCGA tumours read on one scale across Fig 2C and Fig 4A.
# Data range here is -0.867..+1.323, i.e. inside the shared window; do NOT
# re-derive it from this figure, or the cross-figure comparison breaks.
ylim <- c(-1.35, 1.45)

CLUST <- c("2" = "#2980B9", "3" = "#E67E22", "6" = "#27AE60")
d[, cl := factor(as.character(as.integer(cn)), levels = c("2", "3", "6"))]
q[, cl := factor(as.character(as.integer(cn)), levels = c("2", "3", "6"))]
nlabs <- d[, .N, by = cl][order(cl)]

# --------------------------------------------------------------- format ------
# P values are typeset as "6.2 x 10^-5" with Unicode superscript digits, so that panel
# C matches the in-panel annotation of panel A. Plain sprintf("%.1e", p) prints 6.2e-05.
# The minus is U+2212, NOT the superscript minus U+207B: the plotting device has no
# glyph for U+207B and prints an empty box (verified by rendering both, 2026-11-27).
fmt_p <- function(p) {
  e  <- floor(log10(p)); m <- p / 10^e
  map <- c("0" = "\u2070", "1" = "\u00b9", "2" = "\u00b2", "3" = "\u00b3",
           "4" = "\u2074", "5" = "\u2075", "6" = "\u2076", "7" = "\u2077",
           "8" = "\u2078", "9" = "\u2079", "-" = "\u2212")
  ex <- paste(map[strsplit(as.character(e), "")[[1]]], collapse = "")
  sprintf("%.1f \u00d7 10%s", m, ex)
}

# ------------------------------------------------------------------- A ------
# Two typographic variants are produced from the same objects:
#   fig4.*        reading draft -- each panel carries its claim as a title+subtitle
#   fig4_print.*  submission   -- NO in-panel titles (spec §7), statistics annotated
#                                 inside the panel, everything else in the caption
set.seed(11)
big <- d[cl != "6"]
pA <- ggplot(d, aes(cl, score)) +
  geom_hline(yintercept = median(d$score), linetype = 3, linewidth = 0.3, colour = "grey55") +
  geom_boxplot(data = big, aes(fill = cl), width = 0.55, outlier.shape = NA,
               linewidth = 0.35, colour = "grey25") +
  geom_segment(data = d[, .(m = median(score)), by = cl][cl == "6"],
               aes(x = 0.72, xend = 1.28, y = m, yend = m), linewidth = 0.4, colour = "grey25") +
  geom_jitter(aes(colour = cl), width = 0.14, height = 0, size = 1.1, alpha = 0.85) +
  scale_fill_manual(values = CLUST, guide = "none") +
  scale_colour_manual(values = CLUST, guide = "none") +
  scale_x_discrete(labels = setNames(sprintf("%s\n(n=%d)", nlabs$cl, nlabs$N), nlabs$cl)) +
  scale_y_continuous(limits = ylim) +
  labs(x = "Copy-number cluster", y = "Six-gene lipid score")

# ------------------------------------------------------------------- B ------
# Discrete dosage strip. A fitted line is deliberately NOT drawn: the values are
# coarsely discretised (only eight distinct levels) and 28 of 50 samples sit at the
# ceiling of 25, so a straight line would run through a region with no variation
# and would imply a linear test that the data cannot support (PI, 2026-11-26).
qb  <- q[is.finite(cn_12q) & is.finite(score)]
xb  <- sort(unique(qb$cn_12q))
qb[, xf := factor(cn_12q, levels = xb)]
N_CEIL <- sum(qb$cn_12q == max(qb$cn_12q))
stopifnot(N_CEIL == 28L, length(xb) == 8L,
          abs(cor(qb$cn_12q, qb$score) + 0.090) < 0.002)   # the number printed below
yceil <- ylim[2] - 0.05
pB <- ggplot(qb, aes(xf, score)) +
  geom_hline(yintercept = median(d$score), linetype = 3, linewidth = 0.3, colour = "grey55") +
  stat_summary(fun = median, geom = "crossbar", width = 0.55,
               linewidth = 0.30, colour = "grey40") +
  geom_point(aes(colour = cl), size = 1.25, alpha = 0.9,
             position = position_jitter(width = 0.13, height = 0, seed = 7)) +
  # bracket over the ceiling class: x positions are the discrete levels
  annotate("segment", x = length(xb) - 0.40, xend = length(xb) + 0.40,
           y = yceil, yend = yceil, linewidth = 0.3, colour = "grey25") +
  annotate("segment", x = c(length(xb) - 0.40, length(xb) + 0.40),
           xend = c(length(xb) - 0.40, length(xb) + 0.40),
           y = yceil, yend = yceil - 0.055, linewidth = 0.3, colour = "grey25") +
  annotate("text", x = length(xb) - 0.52, y = yceil - 0.02,
           hjust = 1, size = 1.95, colour = "grey25", fontface = "italic",
           label = sprintf("%d of %d at ceiling", N_CEIL, nrow(qb))) +
  annotate("text", x = 1, y = ylim[1] + 0.10, hjust = 0, size = 1.95, colour = "grey30",
           label = "80% power to detect |r| = 0.39") +
  scale_colour_manual(values = CLUST, name = "Cluster",
                      guide = guide_legend(title.position = "left",
                                           override.aes = list(size = 1.8))) +
  scale_x_discrete(labels = as.character(xb)) +
  scale_y_continuous(limits = ylim) +
  labs(x = "12q13\u201315 dosage (mean copy number)", y = NULL) +
  theme(legend.background = element_blank(), legend.key.size = unit(0.30, "cm"),
        axis.text.x = element_text(size = 5.9))

# ------------------------------------------------------------------- C ------
# Specification curve. The five partial correlations are joined in sequence, so the
# near-vertical path states the claim directly: adjustment moves the estimate by
# almost nothing. A forest plot shows only that each interval clears zero, which is
# a weaker statement and the same visual grammar as four other panels (PI, 2026-11-26).
fr[, ypos := as.numeric(model)]
stopifnot(diff(sort(fr$ypos)) == 1, nrow(fr) == 5L)
# two-line labels: the single-line forms were ~1.4 in wide and squeezed the plotting
# area to 0.7 in inside a 2.1 in column (observed 2026-11-27)
YLAB <- c("unadjusted"                       = "unadjusted",
          "+ purity"                         = "+ purity",
          "+ purity, grade, mitotic"         = "+ purity, grade,\nmitotic",
          "+ adipocyte marker panel"         = "+ adipocyte\nmarker panel",
          "+ purity, grade, mitotic, marker" = "+ purity, grade,\nmitotic, marker")
stopifnot(setequal(names(YLAB), as.character(fr$model)))
pC <- ggplot(fr, aes(r, ypos)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_vline(xintercept = fr[model == "unadjusted", r], linetype = 2, linewidth = 0.3,
             colour = "grey35") +
  # the path is drawn first so that points and intervals sit on top of it
  geom_path(aes(group = 1), linewidth = 0.62, colour = "grey30", lineend = "round") +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0,
                linewidth = 0.42, colour = "grey55") +
  geom_point(size = 2.0, shape = 21, fill = "#2980B9", colour = "grey10", stroke = 0.45) +
  # fixed x so the five labels stack as a column instead of jogging with each CI
  geom_text(aes(x = 1.00, label = sprintf("r = %.3f\nP = %s", r, fmt_p(p))),
            hjust = 0, size = 1.85, colour = "grey25", lineheight = 0.92) +
  # xlim out to 1.75 keeps the r/P labels inside the panel: at 1.30 the longest
  # ("P = 6.2 x 10-5") ran past the right edge and was clipped (2026-11-26)
  scale_x_continuous(limits = c(0, 1.75), breaks = seq(0, 0.8, 0.2)) +
  scale_y_continuous(breaks = fr$ypos, labels = YLAB[as.character(fr$model)],
                     limits = c(0.45, 5.55), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Partial r with copy-number cluster", y = NULL) +
  theme(axis.text.y = element_text(size = 5.9, lineheight = 0.88))

# ------------------------------------------------------------------- D ------
# Three slope segments on ONE dosage axis. The claim is that the sign of the
# within-cluster relation is not shared; three fitted segments drawn on a common
# scale say that at a glance, whereas three facet scatterplots made the reader
# compare slopes by eye and duplicated panel B's grammar (PI, 2026-11-26).
qd <- q[is.finite(cn_12q) & is.finite(score)]
qd[, cl := factor(as.character(as.integer(cn)), levels = c("2", "3", "6"))]
dcor <- qd[, {
  ct <- suppressWarnings(cor.test(cn_12q, score))
  .(r = unname(ct$estimate), p = ct$p.value, n = .N)
}, by = cl]
cat("== D: within-cluster dosage r ==\n"); print(dcor)
stopifnot(abs(dcor[cl == "2", r] - 0.036) < 0.004,
          abs(dcor[cl == "3", r] + 0.178) < 0.004,
          abs(dcor[cl == "6", r] - 0.880) < 0.006,
          dcor[, all(p > 0.05)])            # none is significant; that is the point

# segment end points are the fitted values at that cluster's own dosage range
seg <- qd[, {
  f  <- lm(score ~ cn_12q)
  xs <- range(cn_12q)
  .(x0 = xs[1], x1 = xs[2],
    y0 = unname(predict(f, data.frame(cn_12q = xs[1]))),
    y1 = unname(predict(f, data.frame(cn_12q = xs[2]))))
}, by = cl]
seg[dcor, on = "cl", `:=`(r = i.r, n = i.n)]
stopifnot(nrow(seg) == 3L,
          abs(seg[cl == "6", y1] - 1.131) < 0.002,   # steepest end point
          abs(seg[cl == "3", y1] - 0.008) < 0.002)

pD <- ggplot(seg) +
  geom_hline(yintercept = median(d$score), linetype = 3, linewidth = 0.3,
             colour = "grey55") +
  geom_segment(aes(x = x0, xend = x1, y = y0, yend = y1, colour = cl),
               linewidth = 0.95, lineend = "round") +
  geom_point(aes(x = x0, y = y0, colour = cl), size = 1.1, shape = 16) +
  geom_point(aes(x = x1, y = y1, colour = cl), size = 1.1, shape = 16) +
  # label at each segment's own midpoint, coloured to match: the three end at the
  # same dosage (25), so end-anchored labels would stack and overflow the panel.
  # Cluster 2 sits just under the median reference line, so its label goes below.
  geom_text(aes(x = (x0 + x1) / 2,
                y = (y0 + y1) / 2 + ifelse(cl == "2", -0.17, 0.14), colour = cl,
                label = sprintf("r = %s", sub("^-", "\u2212", sprintf("%+.2f", r)))),
            size = 1.72, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = CLUST, guide = "none") +
  # the axis stops at the data; labels live inside it, so no clip = "off" is needed
  scale_x_continuous(limits = c(6.5, 26.5), breaks = seq(5, 25, 5)) +
  scale_y_continuous(limits = ylim) +
  labs(x = "12q13\u201315 dosage", y = "Six-gene lipid score")

# ------------------------------------------------------------------- E ------
# Copy-number variables that need no cluster label. Three of them travel with the
# score; ploidy and 12q dosage do not. Spearman throughout, because every one of
# these variables is skewed or coarsely discretised.
CNV <- data.table(
  var = c("paper_Cancer.DNA.fraction", "paper_Subclona.genome.fraction",
          "paper_CIN", "paper_Genome.doublings", "paper_ploidy",
          "paper_avg.CN.12q13.15"),
  lab = c("Cancer DNA fraction", "Subclonal genome fraction", "CIN index",
          "Genome doublings", "Ploidy", "12q13-15 dosage"))
xl <- lapply(CNV$var, function(v) suppressWarnings(as.numeric(cl[[v]])))
CNV[, `:=`(rho = NA_real_, p = NA_real_, n = NA_integer_)]
for (i in seq_len(nrow(CNV))) {
  x  <- xl[[i]]; ok <- is.finite(x) & is.finite(d$score)
  ct <- suppressWarnings(cor.test(x[ok], d$score[ok], method = "spearman"))
  CNV[i, `:=`(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok))]
}
stopifnot(
  abs(CNV[var == "paper_Cancer.DNA.fraction", rho] - 0.414) < 0.002,
  abs(CNV[var == "paper_Subclona.genome.fraction", rho] - 0.432) < 0.002,
  abs(CNV[var == "paper_CIN", rho] - 0.381) < 0.002,
  abs(CNV[var == "paper_ploidy", rho] - 0.060) < 0.005,
  abs(CNV[var == "paper_avg.CN.12q13.15", rho] + 0.127) < 0.002,
  CNV[var %in% c("paper_Cancer.DNA.fraction", "paper_Subclona.genome.fraction",
                 "paper_CIN"), all(p < 0.01)],
  CNV[var %in% c("paper_ploidy", "paper_avg.CN.12q13.15"), all(p > 0.30)])
print(CNV[, .(lab, rho, p, n)])

CNV[, lab := factor(lab, levels = lab[order(rho)])]
CNV[, sig := p < 0.05]
CNV[, `:=`(lo = tanh(atanh(rho) - qnorm(.975) / sqrt(n - 3)),
           hi = tanh(atanh(rho) + qnorm(.975) / sqrt(n - 3)))]

pE <- ggplot(CNV, aes(rho, lab)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_segment(aes(x = lo, xend = hi, y = lab, yend = lab), linewidth = 0.42,
               colour = "grey45") +
  geom_point(aes(fill = sig), shape = 21, size = 2.0, colour = "grey15", stroke = 0.4) +
  geom_text(aes(x = 0.70, label = sprintf("%s  n = %d",
                                          sub("^-", "\u2212", sprintf("%.2f", rho)), n)),
            hjust = 0, size = 1.72, colour = "grey30") +
  scale_fill_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "white"), guide = "none") +
  scale_x_continuous(limits = c(-0.42, 1.02), breaks = seq(-0.4, 0.6, 0.2)) +
  labs(x = "Spearman \u03c1 with the score", y = NULL) +
  theme(axis.text.y = element_text(size = 5.9))

# ------------------------------------------------------------------- F ------
# The cluster association under resampling: drop one sample at a time, then drop
# one whole cluster at a time. Cluster 6 has n = 4, so the last is the strongest
# challenge available to the claim.
loo  <- vapply(seq_len(nrow(d)), function(i) cor(d$score[-i], d$cn[-i]), 0)
loop <- vapply(seq_len(nrow(d)), function(i) cor.test(d$score[-i], d$cn[-i])$p.value, 0)
dcor2 <- rbindlist(lapply(c(2, 3, 6), function(kk)
  data.table(x = sprintf("Drop cluster %d", kk),
             r = cor(d[cn != kk]$score, d[cn != kk]$cn), n = nrow(d[cn != kk]))))
stopifnot(abs(min(loo) - 0.4554) < 0.001, abs(max(loo) - 0.5917) < 0.001,
          all(loop < 0.05),
          abs(dcor2[x == "Drop cluster 2", r] - 0.5415) < 0.001,
          abs(dcor2[x == "Drop cluster 3", r] - 0.6415) < 0.001,
          abs(dcor2[x == "Drop cluster 6", r] - 0.3021) < 0.001)
cat(sprintf("F leave-one-out r %.4f-%.4f, %d/%d P < 0.05; drop cluster 6 r = %.4f\n",
            min(loo), max(loo), sum(loop < 0.05), length(loop),
            dcor2[x == "Drop cluster 6", r]))

lvl <- c("Leave one out", "Drop cluster 2", "Drop cluster 3", "Drop cluster 6")
tabF <- rbind(data.table(x = lvl[1], r = loo, n = nrow(d)), dcor2[, .(x, r, n)])
tabF[, x := factor(x, levels = lvl)]
medF <- tabF[, .(r = median(r), n = n[1]), by = x]

pF <- ggplot(tabF, aes(x, r)) +
  geom_hline(yintercept = 0.5354, linetype = 2, linewidth = 0.35, colour = "grey45") +
  geom_point(size = 0.85, colour = "#7F8C8D", alpha = 0.7,
             position = position_jitter(width = 0.11, height = 0, seed = 5)) +
  geom_segment(data = medF, aes(x = as.numeric(x) - 0.28, xend = as.numeric(x) + 0.28,
                                y = r, yend = r), inherit.aes = FALSE,
               linewidth = 0.5, colour = "grey15") +
  geom_text(data = medF, aes(label = sprintf("n = %d", n)), y = 0.215,
            size = 1.72, colour = "grey35") +
  annotate("text", x = 0.72, y = 0.70, hjust = 0, size = 1.78, colour = "grey20",
           label = sprintf("%d/%d fits P < 0.05", sum(loop < 0.05), length(loop))) +
  scale_x_discrete(labels = c("Leave one\nout (50)", "Drop\ncluster 2",
                              "Drop\ncluster 3", "Drop\ncluster 6")) +
  scale_y_continuous(limits = c(0.20, 0.72), breaks = seq(0.2, 0.7, 0.1)) +
  labs(x = NULL, y = "r with copy-number cluster") +
  theme(axis.text.x = element_text(size = 5.9, lineheight = 0.9))

# ------------------------------------------------------- reading variant -----
# Claims as titles; statistics move into the subtitle so the two never duplicate.
pA_t <- pA + labs(title = "Score rises across copy-number clusters",
                  subtitle = "Spearman r = 0.535, P = 6.2 \u00d7 10\u2212\u2075")
pB_t <- pB + labs(title = "But not with 12q dosage",
                  subtitle = "r = \u22120.090, P = 0.534")
pC_t <- pC + labs(title = "Adjustment never attenuates the association",
                  subtitle = "Error bars: Fisher-z 95% CI; dashed line = unadjusted estimate (0.535)")

# --------------------------------------------------------- print variant -----
# Spec \u00a77: no in-panel titles. The two key statistics stay inside the panel
# because a reader must be able to check them without the caption.
pA_c <- pA + annotate("text", x = 0.58, y = ylim[2] - 0.06, hjust = 0, size = 2.28,
                      colour = "grey20",
                      label = "Spearman r = 0.535, P = 6.2 \u00d7 10\u2212\u2075")
pB_c <- pB + annotate("text", x = 1, y = ylim[2] - 0.06, hjust = 0, size = 2.28,
                      colour = "grey20", label = "r = \u22120.090, P = 0.534")

# ------------------------------------------------------------------- style ---
# Sizes follow specification \u00a77: axis title 7 pt, tick 6.5 pt, in-panel text 6.5 pt,
# panel letter 8 pt bold. (ggplot size is in mm: 6.5 pt = 2.28 mm, 7 pt = 2.46 mm.)
theme_pub <- function() {
  theme_classic(base_size = 7) +
    theme(axis.line  = element_line(linewidth = 0.4, colour = "black"),
          axis.ticks = element_line(linewidth = 0.4, colour = "black"),
          axis.text  = element_text(colour = "black", size = 6.5),
          axis.title = element_text(colour = "black", size = 7),
          legend.text = element_text(colour = "black", size = 6.5),
          legend.title = element_text(colour = "black", size = 6.5),
          plot.title = element_text(colour = "black", size = 7, face = "bold"),
          plot.subtitle = element_text(colour = "grey30", size = 6.5, lineheight = 1.0),
          panel.grid = element_blank(),
          plot.margin = margin(3, 6, 3, 3))
}
# ★ legend.position must come AFTER theme_pub(): theme_classic() is a COMPLETE theme
#   and carries legend.position = "right", which silently overrides a position set on
#   the individual panel (observed 2026-11-25: legend stayed in the right margin
#   although pB asked for c(0.02, 0.99)).
GUIDE <- theme(plot.tag = element_text(size = 8, face = "bold"),
               legend.position = "bottom", legend.direction = "horizontal",
               legend.margin = margin(0, 0, 0, 0),
               legend.box.spacing = unit(3, "pt"), legend.box.margin = margin(2, 0, 0, 0),
               legend.key.size = unit(0.28, "cm"))

pA <- pA + labs(tag = "A") + theme_pub()
pB <- pB + labs(tag = "B") + theme_pub() + GUIDE
pC <- pC + labs(tag = "C") + theme_pub()
pD <- pD + labs(tag = "D") + theme_pub()
pE <- pE + labs(tag = "E") + theme_pub()
pF <- pF + labs(tag = "F") + theme_pub()

fig <- (pA | pB) / (pC | pD) / (pE | pF) +
  plot_layout(heights = c(1, 0.95, 0.95), guides = "collect") &
  theme(legend.position = "bottom")

ggsave(file.path(OUTD, "fig4.pdf"), fig, width = 6.5, height = 9.8, device = cairo_pdf)
ggsave(file.path(OUTD, "fig4.png"), fig, width = 6.5, height = 9.8,
       dpi = 300, bg = "white", type = "cairo")
cat("  [export] fig4\n")
