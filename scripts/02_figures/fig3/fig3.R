# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. This script was written as s564_fig4.R and drew
# "Figure 4" until 2026-11-27, when the six main figures were renumbered
# into first-appearance order (PI ruling; project log s584). Panel letters and
# artwork did not change -- only the figure number did.
# Paths: results/ under LPS_DATA_ROOT; figures written to out/ under LPS_FIG_ROOT.
# ---------------------------------------------------------------------------
# Figure 3 - "within adipocyte-containing regions the score tracks
#                adipocyte content, and the controls bound how far that extends"
#   A  the 9-gene panel vs score, split by compartment (DD / WD / fat):
#      r = 0.14 (P = 0.60) / 0.59 (P = 0.013) / 0.98 (P = 0.002)
#   B  the same three panels x three compartments as a summary grid of r, so the
#      reader can see at once that the panel choice does not matter but the
#      compartment does
#   C  MuSiC adipocyte fraction by compartment (31/53 exactly zero, not confined to DD)
#   D  restricted to the 22 non-zero samples the relation is flat (r = 0.009)
#   E  three estimates of score~fraction with Fisher-z intervals
# Inputs  : results/fig3_panel_scores.csv, lopo_compare.csv
# Outputs : out/fig3.{pdf,png}
# Guards  : all r values asserted against R3's text.
suppressMessages({
  library(data.table); library(ggplot2); library(patchwork)
})

IN   <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "results")
OUTD <- file.path(Sys.getenv("LPS_FIG_ROOT", "."), "out")
dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)

d  <- fread(file.path(IN, "fig3_panel_scores.csv"))
lp <- fread(file.path(IN, "lopo_compare.csv"))

BLUE <- "#2980B9"; ORNG <- "#E67E22"; GOLD <- "#B7950B"; GREY <- "#7F8C8D"

# ---------------------------------------------------------------- stats ------
fit <- function(x, y) {
  ct <- cor.test(x, y)
  c(r = unname(ct$estimate), p = ct$p.value, n = length(x))
}
ci_fisher <- function(r, n, a = 0.05) {
  z <- atanh(r); h <- qnorm(1 - a / 2) / sqrt(n - 3)
  c(lo = tanh(z - h), hi = tanh(z + h))
}
fmt_p <- function(p) {          # vectorised: called on whole columns as well
  out <- sprintf("%.3f", p)
  small <- !is.na(p) & p < 1e-3
  out[small] <- sprintf("%.1e", p[small])
  out
}
num   <- function(x, dg = 3) sub("^-", "\u2212", sprintf(paste0("%.", dg, "f"), x))

PANELS <- c(panel_full = "Full (9)", panel_core = "Core (4)", panel_string = "Stringent (15)")
GROUPS <- c("DD", "WD", "fat")

# A + B: every panel x every group
grid <- rbindlist(lapply(names(PANELS), function(p) {
  rbindlist(lapply(GROUPS, function(g) {
    s <- d[comp == g]
    if (nrow(s) < 4 || sd(s[[p]]) < 1e-9) {
      return(data.table(panel = p, grp = g, r = NA_real_, p = NA_real_, n = nrow(s)))
    }
    st <- fit(s[[p]], s$score)
    data.table(panel = p, grp = g, r = st["r"], p = st["p"], n = st["n"])
  }))
}))

cat("== r by panel x compartment ==\n")
print(dcast(grid, panel ~ grp, value.var = "r")[, lapply(.SD, function(v)
  if (is.numeric(v)) round(v, 3) else v)])
print(dcast(grid, panel ~ grp, value.var = "p")[, lapply(.SD, function(v)
  if (is.numeric(v)) signif(v, 2) else v)])

wd <- d[comp == "WD"]
st_wd <- setNames(lapply(names(PANELS), function(p) fit(wd[[p]], wd$score)), names(PANELS))
stopifnot(abs(st_wd$panel_full["r"] - 0.591) < 0.002,
          abs(st_wd$panel_core["r"] - 0.576) < 0.002,
          abs(st_wd$panel_string["r"] - 0.589) < 0.002)
stopifnot(abs(grid[panel == "panel_full" & grp == "DD", r] - 0.138) < 0.004,
          abs(grid[panel == "panel_full" & grp == "fat", r] - 0.984) < 0.004)
stopifnot(grid[panel == "panel_full" & grp == "DD", p] > 0.5)   # the DD relation is absent

# C / D / E quantities
s_raw <- fit(d$score,     d$Adipocyte)
s_adj <- fit(d$score_adj, d$Adipocyte)
s_lop <- fit(lp$score,    lp$Adip_LOPO)
nz    <- d[Adipocyte > 0]
s_nz  <- fit(nz$score, nz$Adipocyte)
s_pan <- fit(d$score, d$panel_full)
stopifnot(abs(s_raw["r"] - 0.532) < 0.002,
          abs(s_adj["r"] - 0.455) < 0.003,
          abs(s_lop["r"] - 0.548) < 0.003,
          abs(s_nz["r"] - 0.009) < 0.003)
cat(sprintf("\nC raw %.3f  adj %.3f  LOPO %.3f | D non-zero r %.4f n %d\n",
            s_raw["r"], s_adj["r"], s_lop["r"], s_nz["r"], s_nz["n"]))

# ------------------------------------------------------------------- style ---
theme_pub <- function() {
  theme_classic(base_size = 7) +
    theme(axis.line  = element_line(linewidth = 0.4, colour = "black"),
          axis.ticks = element_line(linewidth = 0.4, colour = "black"),
          axis.text  = element_text(colour = "black", size = 6.2),
          axis.title = element_text(colour = "black", size = 6.8),
          panel.grid = element_blank(),
          plot.tag   = element_text(size = 9, face = "bold"),
          plot.margin = margin(3, 5, 3, 3))
}
GUIDE <- theme(legend.position = "bottom", legend.direction = "horizontal",
               legend.margin = margin(0, 0, 0, 0),
               legend.box.spacing = unit(2, "pt"), legend.box.margin = margin(1, 0, 0, 0),
               legend.key.size = unit(0.26, "cm"),
               legend.text = element_text(size = 5.8))

YL <- c(-1.35, 1.45)
xr <- range(wd$panel_full); xr <- c(floor(xr[1] * 2) / 2, ceiling(xr[2] * 2) / 2)

# ------------------------------------------------------------------- A ------
GRPCOL <- c(DD = ORNG, WD = BLUE, fat = GOLD)
mkA <- function(g, tag = NULL) {
  s <- d[comp == g]
  st <- grid[panel == "panel_full" & grp == g]
  p <- ggplot(s, aes(panel_full, score)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey85") +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 0.45,
                colour = "grey20", fill = "grey82") +
    geom_point(shape = 21, fill = GRPCOL[[g]], colour = "white", stroke = 0.2,
               size = 1.5, alpha = 0.92) +
    scale_y_continuous(limits = YL) +
    labs(x = sprintf("Full panel, z-score (%s)", g), y = NULL)
  if (!is.null(tag)) p <- p + labs(tag = tag, y = "Six-gene lipid score")
  p + annotate("label", x = -Inf, y = Inf, hjust = -0.06, vjust = 1.25, size = 2.0,
               colour = "grey15", lineheight = 0.95,
               label.padding = unit(0.10, "lines"), fill = "white", alpha = 0.90,
               label = sprintf("r = %s\nP = %s; n = %d",
                               num(st$r), fmt_p(st$p), st$n)) + theme_pub()
}
a1 <- mkA("DD",  tag = "A")
a2 <- mkA("WD")
a3 <- mkA("fat")

# ------------------------------------------------------------------- B ------
# summary grid: rows = panel, columns = compartment, cell = r (colour) + r / P
gB <- copy(grid)
gB[, panel := factor(panel, levels = rev(names(PANELS)), labels = rev(PANELS))]
gB[, grp   := factor(grp, levels = GROUPS)]
gB[, lab   := ifelse(is.na(r), "n.d.",
                     sprintf("r = %s\nP = %s", num(r, 2), fmt_p(p)))]
gB[, txtcol := !is.na(r) & r > 0.55]

pB <- ggplot(gB, aes(grp, panel)) +
  geom_tile(aes(fill = r), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = lab, colour = txtcol), size = 1.95, lineheight = 0.92,
            show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = "grey15", `TRUE` = "white")) +
  scale_fill_gradient2(low = "#DCE4EC", mid = "#F7F5F0", high = "#243B53",
                       midpoint = 0.4, limits = c(-0.1, 1.0), na.value = "grey95",
                       name = "r", breaks = c(0, 0.5, 1.0)) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, tag = "B") +
  theme_pub() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x.top = element_text(size = 6.4, face = "bold"),
        axis.text.y = element_text(size = 6.4),
        plot.margin = margin(3, 5, 3, 30),      # room for the panel labels
        legend.position = "right", legend.title = element_text(size = 5.8),
        legend.text = element_text(size = 5.4),
        legend.key.height = unit(0.9, "cm"), legend.key.width = unit(0.24, "cm"))

# ------------------------------------------------------------------- C ------
ORD <- c("DD", "WDLPS", "sWD", "WD", "lipoma", "fat", "Hibernoma")
d[, comp := factor(comp, levels = ORD)]
tab <- d[, .(n = .N, z = sum(Adipocyte == 0)), by = comp][order(comp)]
tab[, lab := sprintf("%s\nn = %d, %d zero", comp, n, z)]
labs_C <- setNames(tab$lab, as.character(tab$comp))

pC <- ggplot(d, aes(comp, Adipocyte)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey75") +
  geom_segment(data = d[, .(m = median(Adipocyte)), by = comp],
               aes(x = as.numeric(comp) - 0.3, xend = as.numeric(comp) + 0.3,
                   y = m, yend = m), inherit.aes = FALSE,
               linewidth = 0.5, colour = "grey20") +
  geom_point(aes(fill = Adipocyte > 0), shape = 21, colour = "grey35",
             stroke = 0.25, size = 1.4,
             position = position_jitter(width = 0.13, height = 0, seed = 3)) +
  scale_fill_manual(values = c(`TRUE` = GOLD, `FALSE` = "white"),
                    labels = c(`TRUE` = "fraction > 0", `FALSE` = "fraction = 0"),
                    name = NULL) +
  scale_x_discrete(labels = labs_C) +
  scale_y_continuous(limits = c(-0.03, 1.03), breaks = seq(0, 1, 0.25)) +
  labs(x = NULL, y = "MuSiC adipocyte fraction", tag = "C") +
  theme_pub() +
  # inside the panel: a bottom legend landed on the seam between C and D and
  # read as D's key. The upper-left of C is empty above the DD/WDLPS/sWD zeros.
  theme(legend.position = c(0.012, 0.99), legend.justification = c(0, 1),
        legend.direction = "vertical",
        legend.background = element_blank(), legend.key = element_blank(),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0, "pt"),
        legend.key.size = unit(0.24, "cm"),
        legend.text = element_text(size = 5.6))

# ------------------------------------------------------------------- D ------
# Binned means over quartiles of the fraction, with the individual samples kept as
# small open circles inside their own bin. A fitted line over 22 points cannot show
# "flat" to the eye and reads as a slope test; four means with intervals do, and they
# also show where the fractions actually sit (17 of 22 above 0.6) (PI, 2026-11-26).
# The bins are drawn at fixed positions 1-4 rather than at their median fraction:
# the fractions cluster between 0.6 and 1.0, so median positions overlapped.
qs <- quantile(nz$Adipocyte, probs = seq(0, 1, 0.25))
qs[1] <- -1e-9                      # keep the minimum inside the first bin
nz[, qbin := cut(Adipocyte, qs, include.lowest = TRUE)]
binstat <- nz[, {
  m  <- mean(score); h <- qt(0.975, .N - 1) * sd(score) / sqrt(.N)
  .(n = .N, xm = median(Adipocyte), m = m, lo = m - h, hi = m + h)
}, by = qbin][order(xm)]
binstat[, xp := 1:.N]
nz[binstat, on = "qbin", xp := i.xp]
GM <- mean(nz$score)
stopifnot(nrow(binstat) == 4L, all(binstat$n >= 5L), sum(binstat$n) == 22L,
          all(binstat$lo <= GM & binstat$hi >= GM),   # every interval covers the mean
          abs(GM - 0.407) < 0.002)
cat("D quartile means:", paste(sprintf("%.3f", binstat$m), collapse = " / "), "\n")
BINLAB <- c(sprintf("%g\u2013%g", round(c(0, qs[2], qs[3]), 2), round(qs[2:4], 2)),
            sprintf(">%g", round(qs[4], 2)))
# n goes into the tick label, as in C; a free-floating n at the bottom of the panel
# sat at the same height as the lowest sample and read as a data label.
BINLAB <- sprintf("%s\nn = %d", BINLAB, binstat$n)

pD <- ggplot(binstat, aes(xp, m)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey85") +
  geom_hline(yintercept = GM, linetype = 2, linewidth = 0.35, colour = "grey45") +
  geom_point(data = nz, aes(x = xp, y = score), inherit.aes = FALSE,
             shape = 21, fill = "white", colour = "grey55", stroke = 0.35, size = 1.25,
             position = position_jitter(width = 0.13, height = 0, seed = 9)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.10, linewidth = 0.45,
                colour = "grey25") +
  geom_point(shape = 21, fill = BLUE, colour = "grey10", stroke = 0.45, size = 2.4) +
  scale_x_continuous(breaks = 1:4, labels = BINLAB, limits = c(0.45, 4.55)) +
  scale_y_continuous(limits = YL) +
  labs(x = "MuSiC adipocyte fraction (quartile)", y = "Six-gene lipid score", tag = "D") +
  annotate("label", x = 0.62, y = 1.42, hjust = 0, vjust = 1, size = 1.9,
           colour = "grey15", lineheight = 0.95,
           label.padding = unit(0.10, "lines"), fill = "white", alpha = 0.92,
           label = sprintf("r = %s, P = %.2f (n = %d)", num(s_nz["r"], 3), s_nz["p"], s_nz["n"])) +
  theme_pub() +
  theme(axis.text.x = element_text(size = 5.7))

# ------------------------------------------------------------------- E ------
est <- data.table(
  model = factor(c("raw", "depth-adjusted", "leave-one-patient-out"),
                 levels = rev(c("raw", "depth-adjusted", "leave-one-patient-out"))),
  r  = c(s_raw["r"], s_adj["r"], s_lop["r"]),
  lo = c(ci_fisher(s_raw["r"], s_raw["n"])[1],
         ci_fisher(s_adj["r"], s_adj["n"])[1],
         ci_fisher(s_lop["r"], s_lop["n"])[1]),
  hi = c(ci_fisher(s_raw["r"], s_raw["n"])[2],
         ci_fisher(s_adj["r"], s_adj["n"])[2],
         ci_fisher(s_lop["r"], s_lop["n"])[2]),
  n  = c(s_raw["n"], s_adj["n"], s_lop["n"]))
est[, y := as.numeric(model)]

pE <- ggplot(est, aes(r, y)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey70") +
  geom_vline(xintercept = unname(s_pan["r"]), linetype = 3, linewidth = 0.4, colour = GREY) +
  annotate("text", x = unname(s_pan["r"]) - 0.015, y = 3.46, hjust = 1, vjust = 0,
           size = 1.95, colour = GREY,
           label = sprintf("whole-cohort panel (%s)", num(s_pan["r"]))) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.16,
                linewidth = 0.45, colour = "grey30") +
  geom_point(size = 1.9, shape = 21, fill = BLUE, colour = "grey15", stroke = 0.4) +
  geom_text(aes(x = hi + 0.015, label = sprintf("r = %s", num(r))),
            hjust = 0, size = 2.0, colour = "grey25") +
  scale_x_continuous(limits = c(0, 0.92), breaks = seq(0, 0.8, 0.2)) +
  scale_y_continuous(breaks = 1:3, labels = levels(est$model),
                     limits = c(0.45, 3.62), expand = c(0, 0)) +
  labs(x = "Correlation with adipocyte fraction", y = NULL, tag = "E") +
  theme_pub()

# =========================================================== assembly =========
row1 <- (a1 | a2 | a3) + plot_layout(widths = c(1, 1, 1))
row4 <- (pD | pE) + plot_layout(widths = c(1, 1))

# each panel already carries theme_pub(); a global `& theme_pub()` here would
# overwrite the per-panel plot.margin and clip panel B's row labels
fig <- row1 / pB / pC / row4 +
  plot_layout(heights = c(1.00, 0.80, 0.95, 1.00))

ggsave(file.path(OUTD, "fig3.pdf"), fig, width = 6.5, height = 8.2, device = cairo_pdf)
ggsave(file.path(OUTD, "fig3.png"), fig, width = 6.5, height = 8.2,
       dpi = 300, bg = "white", type = "cairo")
cat("  [export] fig3\n")
