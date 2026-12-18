# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. This script was written as s563_fig3.R and drew
# "Figure 3" until 2026-11-27, when the six main figures were renumbered
# into first-appearance order (PI ruling; project log s584). Panel letters and
# artwork did not change -- only the figure number did.
# Paths: results/ under LPS_DATA_ROOT; figures written to out/ under LPS_FIG_ROOT.
# ---------------------------------------------------------------------------
# Figure 1 - "the score has no external scale, and its referent is
#                whatever else is in the section"  (6 panels, 2 x 3)
#   A  score distribution in three cohorts of very different composition
#   B  the same score split by compartment label inside one series (GSE221492):
#      DD / WD / fat differ overall, but the difference disappears once samples
#      with no adipocyte signal are removed -> the label is not the referent
#   C  mixed series: score vs MuSiC adipocyte fraction (rises, 31/53 at zero)
#   D  adipocyte-poor series (TCGA-SARC): score vs ADIPOQ (flat)
#   E  the six components along the ordered differentiation sequence
#      (hibernoma -> lipoma -> fat -> WDLPS -> sWD -> WD -> DD): SCD, FASN and
#      PPARG are higher in adipose tissue than in dedifferentiated tumour, while
#      SREBF1, HMGCR and ACLY are not -> the six do not move as one module.
#      Restored from the PLOS SI (S2A Fig) at PI request, 2026-11-26.
#   F  the same pathway associations computed with score A and with A-PPARG
#      (single-cell pathway scores, 65 HALLMARK/KEGG sets, tumour compartment):
#      removing one component reverses what the score "reflects".  Restored from
#      S3C Fig of the same SI.
# Inputs  : results/{TCGA,GSE21122,GSE159659}_Score.csv
#           results/music5_gse221492.csv, gate_tcga.csv
#           results/bulk_cpm.rds + music5_qc_adj.csv   (panel E)
#           results/pathway_vs_score.csv  (panel F; written by the scrna branch)
# Outputs : out/fig1.{pdf,png}
# Guards  : every statistic on the figure is recomputed here and asserted:
#           C r = 0.532 (R2 0.283, P 4.2e-5); D r = -0.010, P 0.95;
#           B Kruskal P = 0.020 across DD/WD/fat, and P = 0.90 once restricted to
#           samples with a non-zero adipocyte fraction;
#           E fat > DD for SCD/FASN/PPARG and not for SREBF1/HMGCR/ACLY;
#           F PPAR rho +0.229 -> -0.453 (P 0.011) and PI3K-AKT-mTOR +0.167 -> +0.631.
suppressMessages({
  library(data.table); library(ggplot2); library(patchwork)
})

IN   <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "results")
OUTD <- file.path(Sys.getenv("LPS_FIG_ROOT", "."), "out")
dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------- inputs -----
rd <- function(f) {
  x <- fread(file.path(IN, f))
  setnames(x, 1:2, c("sample", "score"))
  x[, .(sample, score = as.numeric(score))]
}
tc  <- rd("TCGA_Score.csv");      tc[,  cohort := "TCGA-SARC"]
g22 <- rd("GSE21122_Score.csv");  g22[, cohort := "GSE21122"]
g15 <- rd("GSE159659_Score.csv"); g15[, cohort := "GSE159659"]

cohorts <- rbind(tc, g22, g15)
cohorts[, cohort := factor(cohort,
          levels = c("TCGA-SARC", "GSE21122", "GSE159659"),
          labels = c("TCGA-SARC\nDD (50)",
                     "GSE21122\nsarcoma + fat (158)",
                     "GSE159659\nDD/WD/fat (45)"))]

m5 <- fread(file.path(IN, "music5_gse221492.csv"))
m5[, grp := fifelse(comp == "DD", "DD",
             fifelse(comp == "WD", "WD",
              fifelse(comp == "fat", "Fat", "Other")))]
m5[, grp := factor(grp, levels = c("DD", "WD", "Fat", "Other"))]

tg <- fread(file.path(IN, "gate_tcga.csv"))

# panel E: bulk matrix of the mixed series + its compartment labels
cpm <- readRDS(file.path(IN, "bulk_cpm.rds"))
qcd <- fread(file.path(IN, "music5_qc_adj.csv"))
qcd <- qcd[match(colnames(cpm), sample)]
stopifnot(identical(qcd$sample, colnames(cpm)))
lgb <- log2(cpm + 1)

# panel F: pathway-level Spearman rho for score A and for A-PPARG
# (copied from code_archive_20260925/02_figure_inputs/figS6_data/ on 2026-11-26:
#  fread cannot open the Chinese package path, so the input lives beside the
#  other ASCII inputs and is byte-identical to the archived copy)
pw <- fread(file.path(IN, "pathway_vs_score.csv"))[pool == "P1_tumor_all"]

# ---------------------------------------------------------------- palette ----
GRP <- c(DD = "#E67E22", WD = "#2980B9", Fat = "#B7950B", Other = "#AAB7B8")

# ---------------------------------------------------------------- stats ------
med_of <- function(v) median(v)
iqr_of <- function(v) as.numeric(quantile(v, c(.25, .75)))
by_ch <- cohorts[, .(n = .N, med = med_of(score), sd = sd(score),
                     lo = iqr_of(score)[1], hi = iqr_of(score)[2]), by = cohort]

ct_c <- cor.test(m5$score, m5$Adipocyte)
ct_d <- cor.test(tg$score, tg$ADIPOQ)

# panel B: compartment label vs the same label restricted to detected signal
kB  <- m5[grp %in% c("DD", "WD", "Fat")]
kw_all <- kruskal.test(score ~ grp, data = kB)
kBp <- kB[Adipocyte > 0]
kw_pos <- kruskal.test(score ~ grp, data = kBp)
n_by <- kB[, .N, by = grp]
n_pos <- kBp[, .N, by = grp]
n_pos <- merge(data.table(grp = factor(c("DD", "WD", "Fat"), levels = c("DD","WD","Fat"))),
               n_pos, by = "grp", all.x = TRUE)
n_pos[is.na(N), N := 0L]
zero_by <- kB[, .(N = .N, zero = sum(Adipocyte == 0)), by = grp]

cat(sprintf("A medians: %s (spread %.3f)\n",
            paste(sprintf("%+.3f", by_ch$med), collapse = " / "),
            diff(range(by_ch$med))))
cat(sprintf("B all      : chi2 = %.3f  P = %.4f\n", kw_all$statistic, kw_all$p.value))
cat(sprintf("B detected : chi2 = %.3f  P = %.4f  (n = %d; DD = %d)\n",
            kw_pos$statistic, kw_pos$p.value, nrow(kBp), n_pos[grp == "DD", N]))
cat(sprintf("C r = %+.3f  R2 = %.3f  P = %.3g  n = %d\n",
            ct_c$estimate, ct_c$estimate^2, ct_c$p.value, nrow(m5)))
cat(sprintf("D r = %+.3f  P = %.3g  n = %d\n", ct_d$estimate, ct_d$p.value, nrow(tg)))
cat(sprintf("zero fraction (C): %d/%d   ADIPOQ undetected (D): %d/%d\n",
            sum(m5$Adipocyte == 0), nrow(m5), sum(tg$ADIPOQ == 0), nrow(tg)))

# hard guards: the figure may not drift from the text
stopifnot(abs(ct_c$estimate - 0.532) < 0.002,
          abs(ct_c$estimate^2 - 0.283) < 0.002,
          abs(ct_d$estimate + 0.010) < 0.002,
          ct_d$p.value > 0.5,
          abs(kw_all$p.value - 0.020) < 0.002,
          kw_pos$p.value > 0.8)

num <- function(x, d = 3) sub("^-", "\u2212", sprintf(paste0("%.", d, "f"), x))
# (an fmt_p() that typeset small P values as "4.2 x 10^-5" used to sit here; it was
# never called and its superscript minus U+207B has no glyph in the device font, so it
# would have printed an empty box had anyone wired it up. Removed 2026-11-27.)

YL <- c(-1.35, 1.45)                     # shared y for C and D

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

# ------------------------------------------------------------------- A ------
set.seed(7)
pA <- ggplot(cohorts, aes(cohort, score)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey80") +
  geom_boxplot(width = 0.46, outlier.shape = NA, fill = "white",
               colour = "grey30", linewidth = 0.35) +
  geom_point(colour = "#7F8C8D", size = 0.85, alpha = 0.55,
             position = position_jitter(width = 0.15, height = 0, seed = 7)) +
  geom_segment(data = by_ch, aes(x = as.numeric(cohort) - 0.31,
                                 xend = as.numeric(cohort) + 0.31,
                                 y = med, yend = med),
               linewidth = 0.55, colour = "#C0392B") +
  scale_y_continuous(breaks = seq(-1, 2.5, 0.5), limits = c(-1.35, 2.95)) +
  labs(x = NULL, y = "Six-gene lipid score", tag = "A") +
  annotate("label", x = 2.02, y = 2.55, hjust = 0.5, vjust = 1, size = 2.05,
           colour = "grey20", lineheight = 0.95, label.padding = unit(0.10, "lines"), fill = "white", alpha = 0.92,
           label = sprintf("medians %s  %s  %s\nSD  %s  %s  %s",
                           num(by_ch$med[1]), num(by_ch$med[2]), num(by_ch$med[3]),
                           num(by_ch$sd[1]), num(by_ch$sd[2]), num(by_ch$sd[3])))

# ------------------------------------------------------------------- B ------
dB <- rbind(
  data.table(panel = "All samples",         grp = kB$grp,  score = kB$score),
  data.table(panel = "Adipocytes detected", grp = kBp$grp, score = kBp$score))
dB[, panel := factor(panel, levels = c("All samples", "Adipocytes detected"))]

lab_B <- data.table(
  panel = factor(c("All samples", "Adipocytes detected"),
                 levels = c("All samples", "Adipocytes detected")),
  x = 2, y = c(1.44, 1.44),
  label = c(sprintf("P = %.2f\nDD %d/%d at 0", kw_all$p.value,
                    zero_by[grp == "DD", zero], zero_by[grp == "DD", N]),
            sprintf("P = %s\nDD n = %d", num(kw_pos$p.value, 2), n_pos[grp == "DD", N])))

set.seed(11)
pB <- ggplot(dB, aes(grp, score)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey80") +
  geom_point(aes(colour = grp), size = 1.3, alpha = 0.85,
             position = position_jitter(width = 0.13, height = 0, seed = 11)) +
  geom_segment(data = dB[, .(med = median(score)), by = .(panel, grp)],
               aes(x = as.numeric(grp) - 0.27, xend = as.numeric(grp) + 0.27,
                   y = med, yend = med), inherit.aes = FALSE,
               linewidth = 0.5, colour = "grey15") +
  facet_wrap(~ panel, nrow = 1) +
  geom_label(data = lab_B, aes(x = x, y = y, label = label), inherit.aes = FALSE,
             size = 2.0, colour = "grey20", lineheight = 0.95, vjust = 1,
             label.padding = unit(0.10, "lines"),
             fill = "white", alpha = 0.90) +
  scale_colour_manual(values = GRP, guide = "none") +
  scale_y_continuous(limits = c(-1.35, 1.45), breaks = seq(-1, 1.5, 0.5)) +
  labs(x = NULL, y = "Six-gene lipid score", tag = "B") +
  theme_pub() +
  theme(strip.background = element_blank(),
        strip.text = element_text(size = 6.3, face = "bold"),
        panel.spacing.x = unit(6, "pt"))

# ------------------------------------------------------------------- C ------
# The zero stack, drawn as open circles, is itself the ridge: 31 of 53 samples sit
# at a fraction of exactly zero, so one fit over all 53 describes a step rather than
# a slope. The fit is therefore drawn only over the 22 samples with a detectable
# fraction (r = 0.009, dashed), where the published r = 0.532 has nothing left to
# explain (PI, 2026-11-26). A density ridge was tried first and dropped: it sat on
# top of the 31 circles and added no information they did not already carry.
set.seed(3)
m5[, zero := Adipocyte == 0]
nz5    <- m5[Adipocyte > 0]
ct_nz  <- cor.test(nz5$Adipocyte, nz5$score)
stopifnot(sum(m5$zero) == 31L, nrow(nz5) == 22L,
          abs(ct_nz$estimate - 0.009) < 0.002, ct_nz$p.value > 0.5,
          min(nz5$Adipocyte) > 0, max(nz5$Adipocyte) < 1)
pC <- ggplot(m5, aes(Adipocyte, score)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey85") +
  geom_smooth(data = nz5, method = "lm", formula = y ~ x, se = FALSE,
              linewidth = 0.55, colour = "grey25", linetype = 2) +
  geom_point(data = m5[zero == TRUE], shape = 21, fill = "white", colour = "grey55",
             stroke = 0.40, size = 1.55) +
  geom_point(data = m5[zero == FALSE], aes(fill = grp), shape = 21, colour = "white",
             stroke = 0.18, size = 1.45, alpha = 0.95) +
  scale_fill_manual(values = GRP, name = NULL) +
  scale_y_continuous(limits = YL) +
  scale_x_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.25)) +
  labs(x = "MuSiC adipocyte fraction", y = "Six-gene lipid score", tag = "C") +
  guides(fill = guide_legend(nrow = 1, override.aes = list(size = 1.8))) +
  annotate("label", x = 0.46, y = 1.42, hjust = 0, vjust = 1, size = 1.95,
           colour = "grey20", lineheight = 0.95, label.padding = unit(0.10, "lines"),
           fill = "white", alpha = 0.92,
           label = sprintf("all %d:  r = %s\nnon-zero %d:  r = %s",
                           nrow(m5), num(ct_c$estimate), nrow(nz5), num(ct_nz$estimate))) +
  theme_pub() + GUIDE

# ------------------------------------------------------------------- D ------
pD <- ggplot(tg, aes(ADIPOQ, score)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey80") +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 0.45,
              colour = "grey25", fill = "grey82") +
  geom_point(shape = 21, fill = "#7F8C8D", colour = "white", stroke = 0.18,
             size = 1.45, alpha = 0.95) +
  scale_y_continuous(limits = YL) +
  scale_x_continuous(limits = c(-0.25, 7)) +
  labs(x = "ADIPOQ (log2 CPM)", y = NULL, tag = "D") +
  annotate("label", x = 1.05, y = 1.44, hjust = 0, vjust = 1, size = 2.05,
           colour = "grey20", lineheight = 0.95, label.padding = unit(0.10, "lines"), fill = "white", alpha = 0.90,
           label = sprintf("r = %s, P = %.2f", num(ct_d$estimate), ct_d$p.value)) +
  theme_pub()

# ------------------------------------------------------------------- E ------
# The six components along the ordered differentiation sequence. Fill is the
# group mean log2 CPM expressed as a difference from the dedifferentiated group,
# so every row sits on one scale and the panel answers a single question: does
# this component climb toward adipose tissue?  Restored from S2A Fig.
ORD <- c("Hibernoma", "lipoma", "fat", "WDLPS", "sWD", "WD", "DD")
G6  <- c("SREBF1", "SCD", "HMGCR", "ACLY", "PPARG", "FASN")
stopifnot(all(G6 %in% rownames(lgb)))
qcd[, grp := factor(comp, levels = ORD)]
stopifnot(!any(is.na(qcd$grp)))

tabE <- CJ(gene = G6, grp = ORD)[, grp := factor(grp, levels = ORD)][order(gene, grp)]
tabE[, mu := vapply(seq_len(.N), function(i) mean(lgb[gene[i], qcd$grp == grp[i]]), 0)]
tabE[, d  := mu - mu[grp == "DD"], by = gene]

wE <- dcast(tabE, gene ~ grp, value.var = "mu")
UP   <- c("SCD", "FASN", "PPARG")          # adipocyte-side components
FLAT <- c("SREBF1", "HMGCR", "ACLY")       # lipogenic enzymes that do not follow
stopifnot(all(wE[gene %in% UP,   fat - DD] > 1.5),
          all(wE[gene %in% FLAT, fat - DD] < 0.5))
cat(sprintf("E fat-minus-DD log2CPM: %s\n",
            paste(sprintf("%s %+.2f", wE$gene, wE$fat - wE$DD), collapse = " | ")))

nE <- qcd[, .N, by = grp][order(grp)]
xlabE <- setNames(sprintf("%s\n(%d)", nE$grp, nE$N), as.character(nE$grp))

pE <- ggplot(tabE, aes(grp, gene)) +
  geom_tile(aes(fill = d), colour = "white", linewidth = 0.7) +
  scale_fill_gradient2(low = "#2C7FB8", mid = "white", high = "#C0392B",
                       midpoint = 0, limits = c(-1.6, 4.8), oob = scales::squish,
                       name = "\u0394 log2 CPM",
                       guide = guide_colourbar(barwidth = unit(1.9, "cm"),
                                               barheight = unit(0.14, "cm"),
                                               ticks = FALSE,
                                               title.position = "top",
                                               title.hjust = 0)) +
  scale_x_discrete(labels = xlabE, expand = c(0, 0)) +
  scale_y_discrete(limits = rev(G6), expand = c(0, 0)) +
  labs(x = "Histological state", y = NULL, tag = "E") +
  theme_pub() +
  theme(axis.text.x = element_text(size = 5.6, lineheight = 0.85),
        axis.text.y = element_text(size = 6.0, face = "italic"),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.title = element_text(size = 5.6),
        legend.text = element_text(size = 5.4),
        legend.key.size = unit(0.22, "cm"),
        legend.box.spacing = unit(1, "pt"),
        panel.grid = element_blank())

# ------------------------------------------------------------------- F ------
# Pathway associations of the score with and without PPARG. The single-cell
# pathway scores are the ones behind S3C Fig of the PLOS SI; only the tumour
# compartment is used, so the comparison is not confounded by adipocytes.
stopifnot(nrow(pw) == 65)
get1 <- function(pat, col) {
  v <- as.numeric(pw[grepl(pat, pathway), get(col)])
  stopifnot(length(v) == 1); v
}
stopifnot(abs(get1("^KEGG_PPAR_SIGNALING_PATHWAY$", "rho_tum") - 0.229) < 0.002,
          abs(get1("^KEGG_PPAR_SIGNALING_PATHWAY$", "rho_tum_noPP") + 0.453) < 0.002,
          abs(get1("^HALLMARK_PI3K_AKT_MTOR_SIGNALING$", "rho_tum") - 0.167) < 0.002,
          abs(get1("^HALLMARK_PI3K_AKT_MTOR_SIGNALING$", "rho_tum_noPP") - 0.631) < 0.002)

pw[, `:=`(rA = as.numeric(rho_tum), rB = as.numeric(rho_tum_noPP))]
hi <- data.table(
  rA = c(0.2294, 0.1665), rB = c(-0.4532, 0.6306),
  lab = c("PPAR signaling", "PI3K-AKT-mTOR"))
cat(sprintf("F rho(A) vs rho(A-PPARG): r = %.3f over %d gene sets\n",
            cor(pw$rA, pw$rB), nrow(pw)))

pF <- ggplot(pw, aes(rA, rB)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey85") +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey85") +
  geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.32, colour = "grey55") +
  geom_point(shape = 21, fill = "#95A5A6", colour = "white", stroke = 0.18,
             size = 1.05, alpha = 0.9) +
  geom_point(data = hi, aes(fill = lab), shape = 21, size = 2.0,
             colour = "grey10", stroke = 0.4) +
  geom_text(data = hi, aes(label = lab), hjust = 0.02, vjust = -0.9,
            size = 1.95, colour = "grey15", show.legend = FALSE) +
  scale_fill_manual(values = c("PPAR signaling" = "#C0392B",
                               "PI3K-AKT-mTOR" = "#2980B9"), guide = "none") +
  scale_x_continuous(limits = c(-0.80, 0.80), breaks = seq(-0.8, 0.8, 0.4)) +
  scale_y_continuous(limits = c(-0.80, 0.80), breaks = seq(-0.8, 0.8, 0.4)) +
  labs(x = expression(rho ~ "with score A"), y = expression(rho ~ "with A" - PPARG),
       tag = "F") +
  theme_pub() +
  theme(legend.position = "none")

# =========================================================== assembly =========
fig <- (pA | pB) / (pC | pD) / (pE | pF) +
  plot_layout(heights = c(1, 1, 0.86), guides = "collect") &
  theme_pub() & GUIDE

for (nm in "fig1") {
  ggsave(file.path(OUTD, paste0(nm, ".pdf")), fig, width = 6.5, height = 9.9,
         device = cairo_pdf)
  ggsave(file.path(OUTD, paste0(nm, ".png")), fig, width = 6.5, height = 9.9,
         dpi = 300, bg = "white", type = "cairo")
  cat("  [export]", nm, "\n")
}
