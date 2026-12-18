# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. This script was written as s570_fig1c.R and drew
# "Figure 1" until 2026-11-27, when the six main figures were renumbered
# into first-appearance order (PI ruling; project log s584). Panel letters and
# artwork did not change -- only the figure number did.
# Paths: results/ under LPS_DATA_ROOT; figures written to out/ under LPS_FIG_ROOT.
# ---------------------------------------------------------------------------
# Figure 2 - two readings of the same score, and the four checks that separate them (3 panels)
#   A  the two readings that the paper puts against each other, and the three
#      observable predictions on which they can be told apart (the third is the
#      discriminating one: substitutability)
#   B  the four checks actually run, each with what it returned and what it closes,
#      ending in the single sentence R6 uses ("the four checks above")
# Outputs : out/fig2.{pdf,png}, fig2_print.{pdf,png}
# ★ No numbers, no axes, no in-panel titles: the figure states what was tested and
#   what each test could settle. Values live in the other figures and in the text.

suppressMessages({
  library(data.table); library(ggplot2); library(patchwork)
})

RES  <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "results")
OUTD <- file.path(Sys.getenv("LPS_FIG_ROOT", "."), "out")
dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)

PT <- 0.3528                       # 1 pt in mm, which is geom_text's size unit
INK   <- "#1A1A1A"
GREY  <- "#6E6E6E"
FILL1 <- "white"                   # compositional reading
FILL2 <- "#EDEDED"                 # cell-intrinsic reading
TINT  <- "#D9D9D9"

# =============================================================== panel A =====
# header boxes
hdr <- data.table(
  xmin = c(2, 51.5), xmax = c(48.5, 98),
  title  = c("Compositional reading", "Cell-intrinsic reading"),
  sub    = c("the score reports how much adipose tissue is in the section",
             "the score reports a lipid program inside tumor cells"))

# three predictions; y of the question line and of the answer boxes
blk <- data.table(
  q = c("Does it follow adipose marker genes?",
        "Does it follow the adipocyte fraction?",
        "Can a deconvolution fraction replace the score?"),
  L = c("Yes, wherever adipocytes are present",
        "Yes, and a fraction can stand in for it",
        "Yes: same quantity, a different estimator"),
  R = c("Not as such: it follows the tumor-cell program",
        "Only through shared composition, not as identity",
        "No: the tumor-cell component is missing"),
  qy = c(85.5, 66, 46.5), y0 = c(72.5, 53, 33.5), h = c(11, 11, 11))

hdr[, `:=`(y0 = 88.8, y1 = 99.6)]
blk[, `:=`(y1 = y0 + h, mid = y0 + h / 2)]
blk[, disc := c(FALSE, FALSE, TRUE)]

pA <- ggplot() +
  # headers
  geom_rect(data = hdr, aes(xmin = xmin, xmax = xmax, ymin = y0, ymax = y1),
            fill = c(FILL1, FILL2), colour = INK,
            linetype = c("solid", "dashed"), linewidth = 0.45) +
  geom_text(data = hdr, aes(x = (xmin + xmax) / 2, y = 96.2, label = title),
            fontface = "bold", size = 7.0 * PT, colour = INK) +
  geom_text(data = hdr, aes(x = (xmin + xmax) / 2, y = 92.0, label = sub),
            size = 6.0 * PT, colour = GREY) +
  # question lines, numbered so the closing note can point at the third
  geom_text(data = blk, aes(x = 8, y = qy, label = q), fontface = "italic",
            size = 6.6 * PT, colour = INK, hjust = 0) +
  geom_point(data = blk, aes(x = 3.2, y = qy - 0.6), shape = 21, size = 3.4,
             fill = INK, colour = INK) +
  geom_text(data = blk, aes(x = 3.2, y = qy - 0.6, label = seq_len(nrow(blk))),
            size = 5.2 * PT, colour = "white", fontface = "bold") +
  # answer cells
  geom_rect(data = blk, aes(xmin = 2, xmax = 48.5, ymin = y0, ymax = y1),
            fill = FILL1, colour = INK, linetype = "solid",
            linewidth = ifelse(blk$disc, 0.75, 0.35)) +
  geom_rect(data = blk, aes(xmin = 51.5, xmax = 98, ymin = y0, ymax = y1),
            fill = FILL2, colour = INK, linetype = "dashed",
            linewidth = ifelse(blk$disc, 0.75, 0.35)) +
  geom_text(data = blk, aes(x = 25.25, y = mid, label = L), size = 6.4 * PT,
            colour = INK, lineheight = 0.95) +
  geom_text(data = blk, aes(x = 74.75, y = mid, label = R), size = 6.4 * PT,
            colour = INK, lineheight = 0.95) +
  # the discriminating third prediction
  annotate("text", x = 50, y = 24, size = 6.0 * PT, colour = GREY,
           fontface = "italic",
           label = paste("1 and 2 can hold at the same time; 3 is the one that decides",
                         "which reading survives.", sep = "\n"), lineheight = 1.0) +
  coord_cartesian(xlim = c(0, 100), ylim = c(20.5, 100), expand = FALSE) +
  theme_void()

# =============================================================== panel B =====
BX <- data.table(
  i = 1:4,
  title = c("Distribution\nacross cohorts",
            "Dose-response\ninside a compartment",
            "Zeros and the\ndetection floor",
            "Benchmark against\nknown truth"),
  result = c("same spread in tumors\nwith and without fat",
             "rises with adipocyte\ncontent where fat is present",
             "hard zeros belong to\nthe estimator, not to tissue",
             "fractions carry a\npatient-level offset"),
  close = c("no cut-off carries\nacross cohorts",
            "composition is read\nwhere fat is present",
            "a zero fraction does not\nmean absent fat",
            "no fraction stands in\nfor the score"))

w <- 23.0; g <- (100 - 4 * w) / 3
BX[, `:=`(x0 = (i - 1) * (w + g), x1 = (i - 1) * (w + g) + w)]
BX[, `:=`(xm = (x0 + x1) / 2, y0 = 42, y1 = 92)]

pB <- ggplot() +
  geom_rect(data = BX, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1),
            fill = "white", colour = INK, linewidth = 0.45) +
  # result / consequence divider
  geom_segment(data = BX, aes(x = x0 + 2.2, xend = x1 - 2.2, y = 61, yend = 61),
               linewidth = 0.3, colour = GREY) +
  geom_text(data = BX, aes(x = xm, y = 83.5, label = title), fontface = "bold",
            size = 6.6 * PT, colour = INK, lineheight = 0.95) +
  geom_text(data = BX, aes(x = xm, y = 71, label = result), size = 6.2 * PT,
            colour = GREY, lineheight = 0.95) +
  geom_text(data = BX, aes(x = xm, y = 51, label = close), size = 6.2 * PT,
            colour = INK, lineheight = 0.95) +
  # step badge
  geom_point(data = BX, aes(x = x0 + 3.4, y = 88.8), shape = 21, size = 3.6,
             fill = INK, colour = INK) +
  geom_text(data = BX, aes(x = x0 + 3.4, y = 88.8, label = i), size = 5.4 * PT,
            colour = "white", fontface = "bold") +
  # down arrow to the verdict
  geom_segment(aes(x = 50, xend = 50, y = 42, yend = 34.5), linewidth = 0.45,
               colour = INK,
               arrow = arrow(length = unit(1.7, "mm"), type = "closed")) +
  # verdict box
  geom_rect(aes(xmin = 0, xmax = 100, ymin = 3, ymax = 31),
            fill = TINT, colour = INK, linewidth = 0.55) +
  geom_text(aes(x = 50, y = 26.4, label = "What the four checks establish"),
            size = 6.0 * PT, colour = GREY, fontface = "italic") +
  geom_text(aes(x = 50, y = 17,
                label = paste("The referent depends on composition: adipose content where adipocytes",
                              "are present, copy-number context where they are not.", sep = "\n")),
            size = 6.6 * PT, colour = INK, lineheight = 1.45, fontface = "bold") +
  coord_cartesian(xlim = c(0, 100), ylim = c(0, 95.5), expand = FALSE) +
  theme_void()

# ------------------------------------------------------------- variants -----
# --------------------------------------------------------------- panel C -----
# NEW. Six genes x five compartments, % of cells expressing, from the deconvolution
# reference itself (sc_gene_stats.csv). This is the visual answer to "the ambiguity is
# in the gene list": not one of the six is adipocyte-restricted, and three of them
# (SREBF1, HMGCR, ACLY) are expressed in a higher share of tumour cells than of
# adipocytes. Reads the same file as Fig 2B/2C; no new computation.
gs <- fread(file.path(RES, "sc_gene_stats.csv"))
COMP <- c("Adipocyte", "Adipo diff", "Tumor", "Immune", "Stromal")
SIX  <- c("PPARG", "FASN", "SCD", "SREBF1", "ACLY", "HMGCR")
gs[, comp := ifelse(comp == "Adipo diff", "Adipo diff", comp)]
w <- dcast(gs[gene %in% SIX & comp %in% COMP], gene ~ comp, value.var = "pct")
stopifnot(nrow(w) == 6, all(COMP %in% names(w)))
w[, d := Adipocyte - Tumor]
setorder(w, -d)
w[, gene := factor(gene, levels = rev(gene))]   # adipocyte-enriched at the top
cat("\n== C ==  % expressing, ordered by adipocyte - tumour ==\n"); print(w, digits = 3)
stopifnot(
  abs(w[gene == "SCD",    Adipocyte] - 30.9) < 0.1,
  abs(w[gene == "PPARG",  Adipocyte] - 29.4) < 0.1,
  abs(w[gene == "FASN",   Adipocyte] - 21.6) < 0.1,
  abs(w[gene == "SREBF1", Tumor]      - 17.3) < 0.1,
  abs(w[gene == "ACLY",   Tumor]      - 22.2) < 0.1,
  abs(w[gene == "HMGCR",  Tumor]      - 10.2) < 0.1,
  # the claim: three genes are read better in tumour cells than in adipocytes
  sum(w$d < 0) == 3)

L <- melt(w[, c("gene", COMP), with = FALSE], id.vars = "gene",
          variable.name = "comp", value.name = "pct")
L[, comp := factor(comp, levels = COMP)]

theme_c <- function() {
  theme_classic(base_size = 7) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.ticks.length = unit(0, "pt"),
          axis.text.x = element_text(size = 6.0, colour = "black"),
          axis.text.y = element_text(size = 6.4, colour = "black"),
          plot.title = element_text(size = 7, face = "bold"),
          panel.grid = element_blank(),
          legend.position = "bottom",
          legend.key.width = unit(0.9, "cm"), legend.key.height = unit(0.16, "cm"),
          legend.title = element_text(size = 6.0), legend.text = element_text(size = 5.8),
          legend.margin = margin(1, 0, 0, 0),
          plot.margin = margin(2, 3, 2, 3))
}

pC1 <- ggplot(L, aes(comp, gene, fill = pct)) +
  geom_tile(colour = "white", linewidth = 0.65) +
  geom_text(aes(label = sprintf("%.0f", pct), colour = pct > 21), size = 1.95) +
  scale_fill_gradient(low = "#F2F7FB", high = "#0B3C6B", limits = c(0, 38),
                      breaks = c(0, 10, 20, 30), name = "% expressing") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey12"), guide = "none") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "No score gene is adipocyte-restricted") +
  theme_c()

pC2 <- ggplot(w, aes(d, gene)) +
  geom_vline(xintercept = 0, linewidth = 0.32, colour = "grey55") +
  geom_col(aes(fill = d), width = 0.60) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, guide = "none") +
  scale_x_continuous(limits = c(-20, 26), breaks = c(-15, 0, 15),
                     labels = c("\u221215", "0", "+15")) +
  labs(x = "Adipocyte \u2212 tumour (%)", y = NULL) +
  theme_c() +
  theme(legend.position = "none",
        axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        plot.margin = margin(2, 3, 2, 2))

# wrap_elements keeps the pair as ONE panel, so patchwork tags it "C" and does not
# promote the bar chart to a fourth panel "D" (observed 2026-11-26 21:30).
pC <- wrap_elements((pC1 | pC2) + plot_layout(widths = c(3.35, 1)))

# ★ No reading-variant title: a headline in the top-left lands on the panel tag "A"
#   (plot.title.position = "plot" changes nothing here, because panel and plot share
#   their top edge under theme_void). Fig 1 is text by nature -- the verdict box
#   carries the claim -- so the two variants are the same object.
pA_t <- pA

fig_of <- function(a, b, cc) {
  a / b / cc + plot_layout(heights = c(1.06, 0.94, 0.74)) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(size = 8, face = "bold"),
          plot.margin = margin(4, 6, 4, 4),
          plot.title.position = "plot",
          plot.title = element_text(size = 7.5, face = "bold",
                                    margin = margin(0, 0, 6, 0)))
}
fig_read  <- fig_of(pA_t, pB, pC)
fig_print <- fig_of(pA,   pB, pC)

for (nm in c("fig2", "fig2_print")) {
  f <- if (nm == "fig2") fig_read else fig_print
  ggsave(file.path(OUTD, paste0(nm, ".pdf")), f, width = 6.5, height = 9.1,
         device = cairo_pdf)
  ggsave(file.path(OUTD, paste0(nm, ".png")), f, width = 6.5, height = 9.1,
         dpi = 300, bg = "white")
  cat("  [export]", nm, "\n")
}
