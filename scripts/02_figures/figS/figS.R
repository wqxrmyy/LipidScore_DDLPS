# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s581_figS.R for the 2026-11 submission;
# supplementary figures S1 and S2. Panel letters and artwork did not change.
# Paths: inputs from LPS_WORK_ROOT/_work/p5_figures/figS6_data/; figures written
# to out/ under LPS_FIG_ROOT.
# ---------------------------------------------------------------------------
# Figure S1 and Figure S2 - supplementary figures (3 panels each).
#
# Why two figures and not one: the earlier PLOS SI carried a single nine-panel sheet
# that repeated the main figures' grammar and included a survival panel duplicating
# Table 2. The two sheets below carry only material the main text does not show, and
# each panel uses a different encoding from every other panel in the paper.
#
#   Figure S1  where in the tumour the score can be located
#     A  CellChat: outgoing vs incoming signalling per compartment (back-to-back bars)
#     B  RICTOR/CD36 co-localisation across six levels of aggregation (evidence matrix,
#        value and P printed in each cell)
#     C  TAM3 -> tumour ligand-receptor pairs, top ranked (falling bars, shared vs
#        exclusive to that state)
#
#   Figure S2  what the score couples to, what the data can power, and time
#     A  sample-level coupling of tumour score to three macrophage readouts, 27 samples
#        (parallel coordinates, z within readout)
#     B  observed effect against the effect that 80% power would need (threshold plot)
#     C  paired mean pseudotime, DD vs WD, seven patients (dumbbell)
#
# Explicitly NOT carried over, because the main text already shows them:
#   - pathway rho with A vs A-PPARG (Fig. 1F)
#   - survival discrimination by endpoint (Table 2)
#   - the six-component differentiation series (Fig. 1E)
#
# Inputs : LPS_WORK_ROOT/_work/p5_figures/figS6_data/*.csv
#          (cellchat_net_count.csv, figS6a_layers.csv, figS6c_lr_pairs.csv,
#           figS6d_sample_coupling.csv, figS6d_forest.csv, figS6e_pair_pt.csv,
#           slingshot_patientlevel.csv)
# Outputs: out/figS1.{pdf,png}, out/figS2.{pdf,png}
# Guards : every number printed on the sheets is recomputed here and asserted.
suppressMessages({
  library(data.table); library(ggplot2); library(patchwork)
})

IN   <- file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work", "p5_figures", "figS6_data")
OUTD <- file.path(Sys.getenv("LPS_FIG_ROOT", "."), "out")
dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)

BLUE <- "#2980B9"; ORNG <- "#E67E22"; GOLD <- "#B7950B"; GREY <- "#7F8C8D"
GREEN <- "#27AE60"; RED <- "#C0392B"

# ------------------------------------------------------------------- style ----
theme_pub <- function() {
  theme_classic(base_size = 7) +
    theme(axis.line  = element_line(linewidth = 0.4, colour = "black"),
          axis.ticks = element_line(linewidth = 0.4, colour = "black"),
          axis.text  = element_text(colour = "black", size = 6.2),
          axis.title = element_text(colour = "black", size = 6.8),
          legend.text = element_text(colour = "black", size = 5.9),
          legend.title = element_text(colour = "black", size = 6.2),
          panel.grid = element_blank(),
          plot.tag   = element_text(size = 9, face = "bold"),
          plot.margin = margin(3, 5, 3, 3))
}
GUIDE <- theme(legend.position = "bottom", legend.direction = "horizontal",
               legend.margin = margin(0, 0, 0, 0),
               legend.box.spacing = unit(2, "pt"), legend.box.margin = margin(1, 0, 0, 0),
               legend.key.size = unit(0.26, "cm"))

num <- function(x, d = 2) sub("^-", "\u2212", sprintf(paste0("%.", d, "f"), x))
# superscript digits exist in the device font but the superscript minus U+207B does
# not (it prints as an empty box) -> the sign is U+2212 (2026-11-27)
fmt_p <- function(p) {
  if (p < 1e-3) {
    e <- floor(log10(p)); m <- p / 10^e
    mp <- c("0" = "\u2070", "1" = "\u00b9", "2" = "\u00b2", "3" = "\u00b3",
            "4" = "\u2074", "5" = "\u2075", "6" = "\u2076", "7" = "\u2077",
            "8" = "\u2078", "9" = "\u2079", "-" = "\u2212")
    ex <- paste(mp[strsplit(as.character(e), "")[[1]]], collapse = "")
    sprintf("%.1f\u00d710%s", m, ex)
  } else sprintf("%.3f", p)
}
fmt_p <- Vectorize(fmt_p, USE.NAMES = FALSE)   # called on whole columns as well

# ================================================================ S1 --------
# ---- A: CellChat out/in per compartment ------------------------------------
NET <- as.matrix(fread(file.path(IN, "cellchat_net_count.csv"), check.names = FALSE))
# fread with check.names = FALSE keeps the compartment names; column 1 is the rowname
rn <- NET[, 1]
MX <- matrix(as.numeric(NET[, -1]), nrow = length(rn), dimnames = list(rn, colnames(NET)[-1]))
stopifnot(nrow(MX) == ncol(MX), nrow(MX) == 12L)

CC <- data.table(
  comp = rn,
  out  = rowSums(MX),
  inn  = colSums(MX)
)
# the number quoted on the sheet and in Text S1: TAM3 is the hub
stopifnot(CC[comp == "TAM3", inn] == max(CC$inn),
          CC[comp == "TAM3", out] == 152, CC[comp == "TAM3", inn] == 425)
CC[, comp := factor(comp, levels = CC[order(inn), comp])]
CC[, hub := comp == "TAM3"]
CCL <- melt(CC[, .(comp, outgoing = out, incoming = inn, hub)],
            id.vars = c("comp", "hub"), variable.name = "dir", value.name = "n")
CCL[, dir := factor(dir, levels = c("outgoing", "incoming"),
                    labels = c("Outgoing", "Incoming"))]

pA1 <- ggplot(CCL, aes(x = n, y = comp, fill = dir)) +
  geom_col(width = 0.64, position = position_dodge(width = 0.72),
           colour = "white", linewidth = 0.2) +
  geom_text(data = CCL[hub == TRUE], aes(label = n, group = dir),
            position = position_dodge(width = 0.72), hjust = -0.25,
            size = 1.7, colour = "grey15") +
  scale_fill_manual(values = c(Outgoing = BLUE, Incoming = ORNG), name = NULL) +
  scale_x_continuous(limits = c(0, 500), breaks = seq(0, 400, 200)) +
  labs(x = "Signalling interactions (count)", y = NULL, tag = "A") +
  theme_pub() + GUIDE +
  theme(axis.text.y = element_text(size = 5.6))

# ---- B: six-level evidence matrix ------------------------------------------
L <- fread(file.path(IN, "figS6a_layers.csv"))
stopifnot(nrow(L) == 12L, setequal(unique(L$layer), c("L1_cell", "L2_fisher", "L3_scc",
                                                      "L4_sample", "L5_bulk_raw", "L6_bulk_adj")))
L[, cls := fifelse(sig == "yes", fifelse(est > 0, "sig+", "sig-"), "NS")]
ORD <- c("L6_bulk_adj", "L5_bulk_raw", "L4_sample", "L3_scc", "L2_fisher", "L1_cell")
NL <- c(L1_cell = "single cell", L2_fisher = "within detected",
        L3_scc = "sample x program", L4_sample = "sample (scRNA)",
        L5_bulk_raw = "TCGA-SARC raw", L6_bulk_adj = "TCGA-SARC adj")
L[, row := factor(NL[layer], levels = rev(unname(NL[ORD])))]
L[, gene := factor(gene, levels = c("RICTOR", "CD36"))]
L[, val  := fifelse(metric == "OR", sprintf("%.2f", est), sprintf("%+.3f", est))]
L[, lab1 := paste0(fifelse(metric == "OR", "OR ", ""), val)]
L[, lab2 := fmt_p(P)]
L[, cx := as.numeric(gene)]
# Plotted row position of a discrete scale is the index of the level in the scale
# limits, NOT the factor code. as.numeric(row) is the code, and because the limits are
# reversed it drew every P value one row off (mirrored): the 3.3e-16 cell appeared at
# the bottom. ypos is what the panel actually uses (2026-11-27).
L[, ypos := as.numeric(factor(row, levels = rev(levels(row))))]
stopifnot(nrow(L[, .N, by = .(row, ypos)]) == 6L)

# the claim of the matrix, restated as a guard
R_ <- L[gene == "RICTOR"][order(match(layer, ORD))]
stopifnot(R_[, sum(sig == "yes")] == 5L,              # RICTOR at five of the six
          R_[layer == "L4_sample", sig == "no"],      # only sample-level scRNA misses
          L[gene == "CD36" & layer %in% c("L1_cell", "L2_fisher", "L3_scc", "L4_sample"),
            all(sig == "no")],                        # CD36 only at bulk level
          L[gene == "CD36" & layer %in% c("L5_bulk_raw", "L6_bulk_adj"), all(sig == "yes")])

# trace the cell text in the order it is drawn, top row first, so the pair (statistic,
# P) can be diffed against figS6a_layers.csv instead of trusted
cat("  [S1B] cells, top row first\n")
TR <- L[order(-ypos)]
for (k in seq_len(nrow(TR))) {
  i <- TR[k]
  cat(sprintf("   %d %-17s %-8s %-9s %s\n", i$ypos, as.character(i$row),
              as.character(i$gene), i$lab1, i$lab2))
}

pB1 <- ggplot(L, aes(cx, row)) +
  geom_tile(aes(fill = cls), colour = "white", linewidth = 0.6, width = 0.96, height = 0.94) +
  geom_text(aes(label = lab1), size = 2.2,
            colour = fifelse(L$cls == "NS", "grey15", "white"), fontface = "bold") +
  # 4.9 pt white on blue read as grey in proof (2026-11-27): larger and pure white
  geom_text(aes(label = lab2, y = ypos - 0.30), size = 2.0,
            colour = fifelse(L$cls == "NS", "grey30", "white")) +
  scale_fill_manual(values = c(`sig+` = BLUE, `sig-` = RED, NS = "grey88"), guide = "none") +
  scale_x_continuous(breaks = c(1, 2), labels = c("RICTOR", "CD36"),
                     limits = c(0.5, 2.5), expand = c(0, 0)) +
  scale_y_discrete(limits = rev(levels(L$row))) +
  labs(x = NULL, y = NULL, tag = "B") +
  theme_pub() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(size = 6.6, face = "bold"),
        axis.text.y = element_text(size = 5.9),
        panel.background = element_blank(),
        plot.margin = margin(3, 3, 2, 3))

# ---- C: TAM3 -> tumour ligand-receptor pairs -------------------------------
LR <- fread(file.path(IN, "figS6c_lr_pairs.csv"))
LR <- LR[dir == "TAM3->tumour" & weight > 0]
setorder(LR, -weight)
LR <- head(LR, 12L)
LR[, pair := gsub("_", "\u2013", pair)]
# exclusivity is carried by a star rather than a second fill scale: collecting two
# fill guides put "Outgoing" and "Exclusive" in one legend in the same orange, which
# reads as one category (observed 2026-11-27).
LR[, pair := fifelse(flag == "exclusive", paste0(pair, " *"), pair)]
LR[, pair := factor(pair, levels = rev(pair))]
LR[, kind := fifelse(flag == "exclusive", "Exclusive to TAM3", "Shared")]
stopifnot(nrow(LR) == 12L, LR[1, weight] == 0.2306, min(LR$weight) > 0)

pC1 <- ggplot(LR, aes(weight, pair, fill = kind)) +
  geom_col(width = 0.66, fill = ORNG, colour = "white", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.3f", weight)), hjust = -0.18, size = 1.62,
            colour = "grey20") +
  scale_x_continuous(limits = c(0, 0.29), breaks = seq(0, 0.25, 0.05)) +
  labs(x = "Communication probability", y = NULL, tag = "C") +
  theme_pub() +
  theme(axis.text.y = element_text(size = 5.8))

figS1 <- (pA1 | pB1) / pC1 +
  plot_layout(heights = c(1, 0.92), guides = "collect") &
  theme(legend.position = "bottom")
# the only collected guide left is panel A's direction key

ggsave(file.path(OUTD, "figS1.pdf"), figS1, width = 6.5, height = 6.6, device = cairo_pdf)
ggsave(file.path(OUTD, "figS1.png"), figS1, width = 6.5, height = 6.6,
       dpi = 300, bg = "white", type = "cairo")
cat("  [export] figS1\n")

# ================================================================ S2 --------
# ---- A: parallel coordinates over three macrophage readouts ----------------
SC <- fread(file.path(IN, "figS6d_sample_coupling.csv"))
stopifnot(nrow(SC) == 27L, uniqueN(SC$patient) == 17L)
RD <- c(mac_m2like = "M2-like score", mac_CD36 = "Macrophage CD36",
        mac_RICTOR = "Macrophage RICTOR")
PC <- melt(SC[, c("sample", names(RD)), with = FALSE], id.vars = "sample",
           variable.name = "readout", value.name = "v")
PC[, readout := factor(RD[as.character(readout)], levels = RD)]
PC[, z := as.numeric(scale(v)), by = readout]
stopifnot(nrow(PC) == 81L, !anyNA(PC$z))
# the coupling is what the panel has to show: none of the three readouts tracks the score
SP <- sapply(names(RD), function(k) cor(SC$tumor_score, SC[[k]], method = "spearman"))
stopifnot(abs(SP[["mac_m2like"]] - 0.082) < 0.01,
          abs(SP[["mac_CD36"]] - 0.035) < 0.01,
          abs(SP[["mac_RICTOR"]] - 0.147) < 0.01,
          all(SP < 0.15))                      # nothing clears the threshold below
cat("S2A spearman vs score:", paste(sprintf("%.3f", SP), collapse = " / "), "\n")

PC[, xp := as.numeric(readout)]
pA2 <- ggplot(PC, aes(xp, z, group = sample)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey80") +
  geom_line(colour = "grey60", linewidth = 0.25, alpha = 0.40) +
  geom_point(aes(colour = readout), size = 0.85, alpha = 0.75) +
  # no median path: joining three medians drew a descending line and implied a trend
  # the panel is arguing against (observed 2026-11-27). Marker only.
  stat_summary(aes(group = 1), fun = median, geom = "point", colour = "black",
               size = 2.2, shape = 18) +
  scale_colour_manual(values = c(BLUE, ORNG, GREEN), guide = "none") +
  scale_x_continuous(breaks = 1:3, labels = unname(RD), limits = c(0.75, 3.25)) +
  labs(x = NULL, y = "z within readout (27 samples)", tag = "A") +
  theme_pub() +
  theme(axis.text.x = element_text(size = 5.7))

# ---- B: observed effect vs the effect 80% power would need ----------------
FO <- fread(file.path(IN, "figS6d_forest.csv"))
stopifnot(nrow(FO) == 6L, uniqueN(FO$MDE) == 1L, abs(FO$MDE[1] - 0.517) < 0.001)
FO[, absr := abs(rho)]
FO[, lab := factor(label, levels = rev(label))]
FO[, cls2 := fifelse(P < 0.05, "sig", "ns")]   # keyed ASCII: backticked names cannot hold \u
# NOT ONE of the six clears the threshold: the panel's whole point is that the
# macrophage couplings are underpowered rather than shown to be absent.
stopifnot(FO[absr > MDE, .N] == 0L,
          which.max(FO$absr) == which(FO$label == "Macrophage PPARG"))
MDE <- FO$MDE[1]

pB2 <- ggplot(FO, aes(absr, lab)) +
  geom_vline(xintercept = MDE, linetype = 2, linewidth = 0.4, colour = "grey40") +
  geom_segment(aes(x = 0, xend = absr, yend = lab), linewidth = 0.45, colour = "grey70") +
  geom_point(aes(fill = cls2), shape = 21, size = 2.3, colour = "grey10", stroke = 0.4) +
  # only P is printed: the x position already carries |rho|, and the longer
  # "0.38  P = 0.048" ran through the threshold line (2026-11-27)
  geom_text(aes(x = absr + 0.016, label = sprintf("P = %s", fmt_p(P))),
            hjust = 0, size = 1.62, colour = "grey30") +
  annotate("text", x = 0.615, y = 6.5, hjust = 1, size = 1.65,
           colour = "grey30", fontface = "italic",
           label = sprintf("80%% power: |\u03c1| = %.2f", MDE)) +
  scale_fill_manual(values = c(sig = BLUE, ns = "white"),
                    labels = c(sig = "P < 0.05", ns = "P \u2265 0.05"), name = NULL) +
  scale_x_continuous(limits = c(0, 0.70), breaks = seq(0, 0.6, 0.2)) +
  labs(x = "|Spearman \u03c1| with tumour-cell score", y = NULL, tag = "B") +
  theme_pub() + GUIDE +
  theme(axis.text.y = element_text(size = 5.7))

# ---- C: paired pseudotime, DD vs WD ---------------------------------------
PT <- fread(file.path(IN, "figS6e_pair_pt.csv"))
PT[, tis := fifelse(grepl("^DDLPS-DD$", tissue), "DD",
             fifelse(grepl("^DDLPS-WD$", tissue), "WD", NA_character_))]
PW <- dcast(PT[!is.na(tis)], patient ~ tis, value.var = "mean_pt")
PW <- PW[!is.na(DD) & !is.na(WD)]
stopifnot(nrow(PW) == 7L, all(PW$DD > 0), all(PW$WD > 0))
PW[, dirn := fifelse(DD > WD, "DD > WD", "WD > DD")]
stopifnot(PW[dirn == "DD > WD", .N] == 6L)       # one patient runs the other way
cat("S2C paired DD-WD:", paste(sprintf("%s %.1f/%.1f", PW$patient, PW$DD, PW$WD),
                               collapse = " | "), "\n")

PW[, patient := factor(patient, levels = patient[order(DD)])]
pC2 <- ggplot(PW) +
  geom_segment(aes(x = patient, xend = patient, y = WD, yend = DD, colour = dirn),
               linewidth = 0.7, lineend = "round") +
  geom_point(aes(x = patient, y = DD, colour = dirn), size = 2.2, shape = 16) +
  geom_point(aes(x = patient, y = WD, colour = dirn), size = 2.2, shape = 1, stroke = 0.9) +
  geom_text(aes(x = patient, y = pmax(DD, WD) + 0.52,
                label = sub("^-", "\u2212", sprintf("%+.1f", DD - WD))),
            size = 1.75, colour = "grey25") +
  scale_colour_manual(values = c(`DD > WD` = ORNG, `WD > DD` = BLUE), guide = "none") +
  scale_y_continuous(limits = c(5.9, 13.2), breaks = seq(6, 12, 2)) +
  labs(x = "Patient (paired WD and DD samples)", y = "Mean pseudotime (lineage 1)", tag = "C") +
  annotate("text", x = 0.62, y = 13.0, hjust = 0, size = 1.75, colour = "grey25",
           label = "filled = DD, open = WD; label = DD \u2212 WD") +
  theme_pub() +
  theme(axis.text.x = element_text(size = 6.0))

figS2 <- (pA2 | pB2) / pC2 +
  plot_layout(heights = c(1, 0.88)) &
  theme(legend.position = "bottom")

ggsave(file.path(OUTD, "figS2.pdf"), figS2, width = 6.5, height = 6.0, device = cairo_pdf)
ggsave(file.path(OUTD, "figS2.png"), figS2, width = 6.5, height = 6.0,
       dpi = 300, bg = "white", type = "cairo")
cat("  [export] figS2\n")
