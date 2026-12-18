# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s569_fig6.R for the 2026-11 submission
# and already carried the post-renumbering figure number (Fig 6). Panel letters
# and artwork did not change.
# Paths: results/ under LPS_DATA_ROOT; figures written to out/ under LPS_FIG_ROOT.
# ---------------------------------------------------------------------------
# s569_fig6.R
# Fig 6 (new numbering) -- R5-R6: "Deconvolution fractions carry a predictable offset,
#                 and the score is not interchangeable with them"
#   A  estimated vs true adipocyte fraction, four estimators on the same 72 mixtures
#      -> compression toward the mean (slopes 0.72 / 0.76 / 0.44 / 0.54); dashed line
#      = MuSiC with no patient held out (0.92), so both benchmarks are on the figure
#   B  mean bias against agreement with ADIPOQ in the real cohort (3 estimators;
#      NNLS was never run on GSE221492 and is not invented here) -> best marker
#      agreement, largest bias
#   C  patient-level offset vs that patient's adipocyte marker-gene intensity (n = 17,
#      Spearman 0.632); right facet = the same offset vs profile distance (flat, -0.145)
#   D  4x4 Spearman: three fractions agree at 0.83-0.91, each with the score at 0.60-0.67
#   E  NEW. The same 17 patients x 6 true fractions, MuSiC signed bias as a heat map.
#      One row per patient, so the eye can see that the offset is carried by the patient
#      and keeps its sign across the whole range -- the visual form of
#      "the offset is predictable, not idiosyncratic", and the reason absolute fractions
#      are not comparable between patients. No new computation: reads loo_bias.csv,
#      the same file panel C uses.
# Inputs   : results/benchmark_{music,nnls,bayes}.csv
#            results/benchmark_cibersort_detail.csv   (column A = proportion)
#            results/loo_bias.csv                     (17 patients x 6 fractions)
#            results/methods_comparison.csv           (53 samples, 3 methods)
# Outputs  : out/fig6.{pdf,png}, fig6_print.{pdf,png}

# ★ Why C is a two-facet panel and not an inset: an inset (patchwork::inset_element)
#   nested inside a composed figure breaks tag numbering and panel sizing here
#   (observed 2026-11-25 21:55: tags A,B,C,E,D). Facets keep one object per panel.
# ★ Why E is a full-width row and not a fifth cell: a 17 x 6 tile grid needs the whole
#   6.5 in to keep 0.1 in per tile, and rows must stay stacked for the patient-wise
#   reading to work.
# Guard: every slope, RMSE, bias, rho and n printed on the figure is recomputed here
#        and asserted against R5/R6, so the figure cannot drift from the paragraphs.

suppressMessages({
  library(data.table); library(ggplot2); library(patchwork)
})

IN   <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "results")
OUTD <- file.path(Sys.getenv("LPS_FIG_ROOT", "."), "out")
dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(OUTD))

# ------------------------------------------------------------------ palette --
COLS <- c(MuSiC = "#2980B9", NNLS = "#7F8C8D",
          CIBERSORT = "#B7950B", BayesPrism = "#C0392B")
METH <- names(COLS)

# -------------------------------------------------------------------- data ---
rd <- function(f, col, m) {
  x <- fread(file.path(IN, f)); setnames(x, col, "est")
  x[, .(sample, patient, rep, true, est)][, method := m]
}
b <- rbind(
  rd("benchmark_music.csv",             "music", "MuSiC"),
  rd("benchmark_nnls.csv",              "nnls",  "NNLS"),
  rd("benchmark_cibersort_detail.csv",  "A",     "CIBERSORT"),
  rd("benchmark_bayes.csv",             "bayes", "BayesPrism")
)
b[, method := factor(method, levels = METH)]
stopifnot(nrow(b) == 288, uniqueN(b$sample) == 72)

loo <- fread(file.path(IN, "loo_bias.csv"))
mc  <- fread(file.path(IN, "methods_comparison.csv"))
stopifnot(nrow(loo) == 102, uniqueN(loo$patient) == 17, nrow(mc) == 53)

# ------------------------------------------------------------------- stats ---
st <- b[, .(slope = unname(coef(lm(est ~ true))[2]),
            rmse  = sqrt(mean((est - true)^2)),
            bias  = mean(est - true),
            r     = cor(est, true)), by = method]
cat("== A: 4 estimators, same 72 mixtures ==\n"); print(st, digits = 4)
stopifnot(
  abs(st[method == "MuSiC"]$slope      - 0.72) < 0.006,
  abs(st[method == "NNLS"]$slope       - 0.76) < 0.006,
  abs(st[method == "CIBERSORT"]$slope  - 0.44) < 0.006,
  abs(st[method == "BayesPrism"]$slope - 0.54) < 0.006,
  abs(st[method == "MuSiC"]$rmse       - 0.187) < 0.002,
  abs(st[method == "NNLS"]$rmse        - 0.261) < 0.002,
  abs(st[method == "CIBERSORT"]$rmse   - 0.217) < 0.002,
  abs(st[method == "BayesPrism"]$rmse  - 0.261) < 0.002,
  abs(st[method == "BayesPrism"]$bias  + 0.151) < 0.002,
  abs(st[method == "CIBERSORT"]$bias   + 0.093) < 0.002)

# full-17 MuSiC benchmark (R5: "with no patient held out the slope improved to 0.92")
fs <- unname(coef(lm(est ~ true, loo))[2]); fi <- unname(coef(lm(est ~ true, loo))[1])
fr <- sqrt(mean((loo$est - loo$true)^2))
cat(sprintf("\n== A dashed: all 17 patients, MuSiC ==  slope %.3f  RMSE %.3f  bias %+.3f\n",
            fs, fr, mean(loo$est - loo$true)))
stopifnot(abs(fs - 0.92) < 0.005, abs(fr - 0.153) < 0.002)

# patient-level offset (mean over the six fractions of each patient)
pt <- loo[, .(off = mean(est - true), marker = marker[1], dist = dist[1]), by = patient]
sp_mk <- cor.test(pt$off, pt$marker, method = "spearman")
sp_ds <- cor.test(pt$off, pt$dist,   method = "spearman")
cat(sprintf("\n== C ==  offset %.3f..%.3f  rho(marker) %+.3f (P %.4f)  rho(dist) %+.3f (P %.2f)\n",
            min(pt$off), max(pt$off), sp_mk$estimate, sp_mk$p.value,
            sp_ds$estimate, sp_ds$p.value))
stopifnot(abs(sp_mk$estimate - 0.632) < 0.003, abs(sp_ds$estimate + 0.145) < 0.003)

# bias vs marker agreement (B): 3 estimators only -- NNLS has no real-cohort run
rho_mk <- sapply(c("music", "cibersortx", "bayes"),
                 function(k) cor(mc[[k]], mc$ADIPOQ, method = "spearman"))
cat("\n== B ==\n"); print(round(rho_mk, 3))
stopifnot(abs(rho_mk[["bayes"]] - 0.894) < 0.003,
          abs(rho_mk[["music"]] - 0.782) < 0.003,
          abs(rho_mk[["cibersortx"]] - 0.877) < 0.003)

B <- data.table(
  method = factor(c("MuSiC", "CIBERSORT", "BayesPrism"), levels = METH),
  x = c(rho_mk[["music"]], rho_mk[["cibersortx"]], rho_mk[["bayes"]]),
  y = c(st[method == "MuSiC"]$bias, st[method == "CIBERSORT"]$bias,
        st[method == "BayesPrism"]$bias))
# range of the four patient-level offsets, from the same benchmark (doc 4.1 table)
PR <- data.table(
  method = factor(c("MuSiC", "CIBERSORT", "BayesPrism"), levels = METH),
  lo = c(-0.163, -0.223, -0.325),
  hi = c( 0.158,  0.013,  0.039))
B <- merge(B, PR, by = "method")

# 4x4 Spearman (D)
M <- cor(mc[, .(MuSiC = music, BayesPrism = bayes, CIBERSORT = cibersortx, score)],
         method = "spearman")
cat("\n== D ==\n"); print(round(M, 3))
off_block  <- M[c("MuSiC", "BayesPrism", "CIBERSORT"), c("MuSiC", "BayesPrism", "CIBERSORT")]
with_score <- M[c("MuSiC", "BayesPrism", "CIBERSORT"), "score"]   # diagonal excluded
stopifnot(min(off_block[row(off_block) != col(off_block)]) > 0.82,
          max(off_block[row(off_block) != col(off_block)]) < 0.92,
          min(with_score) > 0.59, max(with_score) < 0.68)

num <- function(x, dg = 2) sub("^-", "\u2212", sprintf(paste0("%.", dg, "f"), x))

# ------------------------------------------------------------------- A -------
pA <- ggplot(b, aes(true, est)) +
  geom_abline(intercept = 0, slope = 1, linetype = 3, linewidth = 0.35, colour = "grey55") +
  geom_abline(intercept = fi, slope = fs, linetype = 2, linewidth = 0.42,
              colour = COLS[["MuSiC"]], alpha = 0.75) +
  geom_point(aes(colour = method), shape = 21, fill = NA, stroke = 0.30, size = 0.95,
             alpha = 0.55) +
  geom_smooth(aes(colour = method), method = "lm", formula = y ~ x, se = FALSE,
              linewidth = 0.55) +
  annotate("text", x = 0.04, y = 0.99, hjust = 0, vjust = 1, size = 2.0,
           colour = COLS[["MuSiC"]],
           label = "dashed: MuSiC, no patient held out (0.92)") +
  scale_colour_manual(values = COLS, name = NULL,
                      labels = function(x) sprintf("%s (%.2f)", x,
                                                   st$slope[match(x, as.character(st$method))])) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  # 1.02, not 1.00: one NNLS mixture sits at 1.00 and would be clipped by the panel edge
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.2)) +
  coord_fixed(ratio = 1, expand = FALSE) +
  labs(x = "True adipocyte fraction", y = "Estimated fraction")

# ------------------------------------------------------------------- B -------
B[, hx := ifelse(method == "CIBERSORT", -0.009, 0.005)]
B[, hj := ifelse(method == "CIBERSORT", 1, 0)]
pB <- ggplot(B, aes(x, y)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey70") +
  geom_segment(aes(x = x, xend = x, y = lo, yend = hi, colour = method),
               inherit.aes = FALSE, linewidth = 0.5, alpha = 0.55) +
  geom_point(aes(colour = method), size = 2.1, shape = 21, fill = "white", stroke = 0.55) +
  geom_text(aes(x = x + hx, label = as.character(method), hjust = hj),
            size = 2.1, colour = "grey20") +
  scale_colour_manual(values = COLS, guide = "none") +
  scale_x_continuous(limits = c(0.750, 0.935), breaks = c(0.76, 0.80, 0.84, 0.88, 0.92)) +
  scale_y_continuous(limits = c(-0.36, 0.20), breaks = c(-0.3, -0.2, -0.1, 0, 0.1)) +
  labs(x = "Spearman \u03c1 with ADIPOQ", y = "Mean bias (estimate \u2212 truth)")

# ------------------------------------------------------------------- C -------
# Rank against rank. Spearman's rho IS a correlation of ranks, so a straight-line fit
# with a normal-theory band answers a different question -- and at n = 17 the width of
# that band is not trustworthy. Ranks are plotted directly, the dotted diagonal is
# perfect rank agreement, and departure from it is exactly what rho measures.
# Two facets, not an inset: the control must be readable at 6.5 pt in print.
# facet labels carry "(rank)" because the axis is a rank, not the raw value: left as
# "(log2)" a reader would read the 1-17 ticks as log2 intensity (2026-11-27).
FLV <- c("marker-gene intensity (rank)", "profile distance (rank)")
L <- rbind(
  pt[, .(facet = FLV[1], x = marker, off)],
  pt[, .(facet = FLV[2], x = dist,   off)])
L[, facet := factor(facet, levels = FLV)]
L[, `:=`(rx = frank(x, ties.method = "average"),
         ry = frank(off, ties.method = "average")), by = facet]
stopifnot(all(L[, .N, by = facet]$N == 17L),
          max(L$rx) == 17, max(L$ry) == 17)
ann <- data.table(
  facet = factor(FLV, levels = levels(L$facet)),
  x = c(1.1, 1.1),
  y = c(18.7, 18.7),
  lab = c(sprintf("\u03c1 = %s, P = %.3f", num(sp_mk$estimate, 3), sp_mk$p.value),
          sprintf("\u03c1 = %s, P = %.2f", num(sp_ds$estimate, 3), sp_ds$p.value)))
pC <- ggplot(L, aes(rx, ry)) +
  geom_abline(intercept = 0, slope = 1, linetype = 3, linewidth = 0.35, colour = "grey55") +
  geom_point(shape = 21, fill = COLS[["MuSiC"]], colour = "white", stroke = 0.30,
             size = 1.7) +
  geom_text(data = ann, aes(x = x, y = y, label = lab), hjust = 0, vjust = 1,
            size = 1.95, colour = "grey15") +
  facet_wrap(~ facet, nrow = 1, strip.position = "bottom") +
  scale_x_continuous(limits = c(0.4, 17.6), breaks = c(1, 5, 10, 15)) +
  # headroom above rank 17 so the rho label never lands on the top-ranked patient;
  # units stay equal on both axes, so the diagonal is still exactly 45 deg
  scale_y_continuous(limits = c(0.4, 19.3), breaks = c(1, 5, 10, 15)) +
  # no x title: the strip labels already carry "(rank)", and a third "Rank (1-17)"
  # under them repeated the word (2026-11-27)
  labs(x = NULL, y = "Patient-level offset (rank)") +
  # equal units on both axes: left free, the identity diagonal runs at ~59 deg in
  # print (y units ~1.65x taller than x units) and reads as a fitted line rather
  # than as a reference the points depart from (2026-11-27)
  coord_fixed(ratio = 1, clip = "off") +
  theme(panel.spacing = unit(8, "pt"),
        strip.text = element_text(size = 5.8))

# ------------------------------------------------------------------- D -------
ORD <- c("MuSiC", "BayesPrism", "CIBERSORT", "score")
D <- as.data.table(as.table(M))
setnames(D, c("row", "col", "rho"))
D[, row := factor(row, levels = rev(ORD))]
D[, col := factor(col, levels = ORD)]
pD <- ggplot(D, aes(col, row, fill = rho)) +
  geom_tile(colour = "white", linewidth = 0.7) +
  geom_text(aes(label = sprintf("%.2f", rho), colour = rho > 0.80),
            size = 2.2, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15")) +
  scale_fill_gradient(low = "#F4F8FB", high = "#1B3B5F", limits = c(0.5, 1),
                      breaks = c(0.6, 0.8, 1.0), name = "Spearman \u03c1",
                      guide = "none") +   # numbers are printed in the tiles
  scale_x_discrete(position = "bottom", labels = ORD) +
  scale_y_discrete(labels = rev(ORD)) +
  labs(x = NULL, y = NULL) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(size = 6.0, colour = "black", angle = 0),
        axis.text.y = element_text(size = 6.0, colour = "black"),
        panel.grid = element_blank(),
        legend.key.width = unit(1.05, "cm"), legend.key.height = unit(0.18, "cm"),
        legend.title = element_text(size = 6.2), legend.text = element_text(size = 5.9),
        legend.margin = margin(0, 0, 0, 0))

# ------------------------------------------------------------------- E -------
# Signed bias per patient per true fraction. Rows are ordered by mean bias so the
# patient-wise structure reads top to bottom; the colour of a row is what stays
# constant, which is the claim (offset is carried by the patient, not by the level).
EB <- copy(loo)[, bias := est - true]
bmin <- min(EB$bias); bmax <- max(EB$bias)
cat(sprintf("\n== E ==  signed bias %.3f..%.3f  mean %+.3f\n",
            bmin, bmax, mean(EB$bias)))
stopifnot(nrow(EB) == 102, uniqueN(EB$patient) == 17,
          abs(EB[patient == "P12", mean(bias)] + 0.136) < 0.005,
          abs(bmin + 0.427) < 0.005, abs(bmax - 0.346) < 0.005)

eord <- EB[, .(m = mean(bias)), by = patient][order(m)]$patient
EB[, patient := factor(patient, levels = eord)]
EB[, tlab := factor(sprintf("%d%%", as.integer(round(true * 100))),
                    levels = sprintf("%d%%", c(5, 10, 20, 40, 60, 80)))]
BLIM <- 0.40
pE <- ggplot(EB, aes(tlab, patient, fill = bias)) +
  geom_tile(colour = "white", linewidth = 0.55) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-BLIM, BLIM),
                       breaks = c(-0.3, 0, 0.3),
                       labels = c("\u22120.3", "0", "+0.3"),
                       name = "Bias (estimate \u2212 truth)",
                       guide = guide_colourbar(barwidth = unit(2.3, "cm"),
                                               barheight = unit(0.18, "cm"))) +
  scale_x_discrete(position = "top") +
  labs(x = "True adipocyte fraction", y = NULL) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.ticks.length = unit(0, "pt"),
        axis.text.x = element_text(size = 6.2, colour = "black"),
        axis.text.y = element_text(size = 5.6, colour = "black"),
        panel.grid = element_blank(),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.title = element_text(size = 6.2), legend.text = element_text(size = 5.9),
        legend.margin = margin(2, 0, 0, 0))

# ------------------------------------------------------------------ style ----
theme_pub <- function() {
  theme_classic(base_size = 7) +
    theme(axis.line  = element_line(linewidth = 0.4, colour = "black"),
          axis.ticks = element_line(linewidth = 0.4, colour = "black"),
          axis.text  = element_text(colour = "black", size = 6.5),
          axis.title = element_text(colour = "black", size = 7),
          plot.title = element_text(colour = "black", size = 7, face = "bold"),
          panel.grid = element_blank(),
          plot.margin = margin(3, 6, 3, 3))
}
# ★ legend.position AFTER theme_pub(): theme_classic() is a complete theme (see s520)
GUIDE <- theme(plot.tag = element_text(size = 8, face = "bold"),
               legend.position = "bottom", legend.direction = "horizontal",
               legend.margin = margin(0, 0, 0, 0),
               legend.box.spacing = unit(3, "pt"), legend.box.margin = margin(2, 0, 0, 0),
               legend.key.size = unit(0.28, "cm"))

sty <- function(p) p + theme_pub() + GUIDE

pA_t <- pA + labs(title = "All four estimators compress the range")
pB_t <- pB + labs(title = "Better marker agreement, larger bias")
pC_t <- pC + labs(title = "The offset is predictable, not idiosyncratic")
pD_t <- pD + labs(title = "Fractions agree with each other, not with the score")
pE_t <- pE + labs(title = "The offset is carried by the patient, not by the level")

fig_of <- function(a, b_, c_, d_, e_) {
  (sty(a) | sty(b_)) / (sty(c_) | sty(d_)) / sty(e_) +
    plot_layout(widths = c(1.15, 1), heights = c(1, 0.92, 1.12),
                guides = "collect") +
    plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom",   # without this the collected guides sit at right
          strip.background = element_blank(),
          strip.placement = "outside",
          strip.text = element_text(size = 7, hjust = 0.5, colour = "black"))
}
fig_read  <- fig_of(pA_t, pB_t, pC_t, pD_t, pE_t)
fig_print <- fig_of(pA,   pB,   pC,   pD,   pE)

for (nm in c("fig6", "fig6_print")) {
  f <- if (nm == "fig6") fig_read else fig_print
  ggsave(file.path(OUTD, paste0(nm, ".pdf")), f, width = 6.5, height = 9.5,
         device = cairo_pdf)
  ggsave(file.path(OUTD, paste0(nm, ".png")), f, width = 6.5, height = 9.5,
         dpi = 300, bg = "white")
  cat("  [export]", nm, "\n")
}
