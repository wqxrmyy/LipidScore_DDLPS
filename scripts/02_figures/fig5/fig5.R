# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. This script was written as s562_fig2_sc.R and drew
# "Figure 2" until 2026-11-27, when the six main figures were renumbered
# into first-appearance order (PI ruling; project log s584). Panel letters and
# artwork did not change -- only the figure number did.
# Paths: results/ under LPS_DATA_ROOT; figures written to out/ under LPS_FIG_ROOT.
# ---------------------------------------------------------------------------
# Figure 5 - the single-cell reference behind every fraction (6 panels)
# Purpose : show what the reference IS, and that the six score genes are not
#           tumor-cell specific.  Nothing here is a new analysis: every value is
#           a summary of the reference actually used for deconvolution.
# Inputs  : results/ref_sce.rds        (49,632 genes x 23,885 cells, GSE221493)
#           _work/p5_figures/fig5_data/umap_cells.csv.gz  (atlas UMAP coordinates, joined by barcode)
# Outputs : results/sc_comp_stats.csv, sc_gene_stats.csv, sc_patient_comp.csv,
#           sc_adipoq_cpm.csv, sc_patient_score.csv
#           out/fig5.{pdf,png}
# Guards  : compartment total must be 23,885; the four held-out patients must be
#           P12/P11/P14/P15 with 157/147/127/71 adipocytes; 938 total adipocytes.
suppressMessages({
  library(SingleCellExperiment); library(Matrix)
  library(data.table); library(ggplot2); library(patchwork)
})

RES   <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "results")
SCSRC <- file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work", "p5_figures", "fig5_data")
OUTD  <- file.path(Sys.getenv("LPS_FIG_ROOT", "."), "out")
dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------- data --------
x  <- readRDS(file.path(RES, "ref_sce.rds"))
cd <- as.data.frame(colData(x))
u  <- fread(file.path(SCSRC, "umap_cells.csv.gz"))

m <- match(cd$cell, u$barcode)
stopifnot(!anyNA(m))
cd$umap1 <- u$umap1[m]; cd$umap2 <- u$umap2[m]
cd$bucket_csv   <- u$bucket[m]
cd$celltype_csv <- u$celltype[m]

cd$comp <- ifelse(cd$celltype_csv == "Normal adipocytes", "Adipocyte",
           ifelse(cd$bucket_csv == "Adipose",           "Adipo diff",
           ifelse(cd$bucket_csv == "Tumor",             "Tumor",
           ifelse(cd$bucket_csv == "Immune",            "Immune", "Stromal"))))
COMP <- c("Adipocyte", "Adipo diff", "Tumor", "Immune", "Stromal")
cd$comp <- factor(cd$comp, levels = COMP)
stopifnot(nrow(cd) == 23885, !anyNA(cd$comp))
stopifnot(identical(as.integer(table(cd$comp)[COMP]),
                    c(938L, 3243L, 3400L, 9117L, 7187L)))

# ---------------------------------------------------- normalise once ----------
cnt <- counts(x)
tot <- Matrix::colSums(cnt)
GENES <- c("PTPRC","CD3E","CD19","JCHAIN","CD68","LYZ","CPA3",
           "PECAM1","ACTA2","COL1A1","MSLN","HBB",
           "MDM2","CDK4","HMGA2",
           "ADIPOQ","PLIN1","FABP4","LPL","CD36","CEBPA",
           "SREBF1","SCD","HMGCR","ACLY","FASN","PPARG")
stopifnot(all(GENES %in% rownames(x)))
sub <- cnt[GENES, ]
norm <- as.matrix(sub)                       # 27 x 23,885 dense: ~5 MB
norm <- log1p(sweep(norm, 2, tot, "/") * 1e4)
rownames(norm) <- GENES

# --------------------------------------------------------- group summaries ---
grp <- model.matrix(~ 0 + cd$comp)
colnames(grp) <- COMP
pct <- (norm > 0) %*% grp
pct <- sweep(pct, 2, colSums(grp), "/") * 100
avg <- norm %*% grp
avg <- sweep(avg, 2, colSums(grp), "/")

gene_stats <- data.table(
  gene = rep(GENES, times = length(COMP)),
  comp = rep(COMP, each = length(GENES)),
  pct  = as.vector(pct),
  mean = as.vector(avg))
fwrite(gene_stats, file.path(RES, "sc_gene_stats.csv"))

comp_stats <- data.table(comp = COMP,
                         n = as.integer(table(cd$comp)[COMP]))
fwrite(comp_stats, file.path(RES, "sc_comp_stats.csv"))

pat <- as.data.table(table(cd$sample, cd$comp))
setnames(pat, c("sample", "comp", "n"))
pat[, frac := n / sum(n), by = sample]
fwrite(pat, file.path(RES, "sc_patient_comp.csv"))

# ------------------------------------------------------------- guards ---------
adipo_by_patient <- tapply(cd$comp == "Adipocyte", cd$sample, sum)
held <- names(sort(adipo_by_patient, decreasing = TRUE))[1:4]
stopifnot(setequal(held, c("P11", "P12", "P14", "P15")))
stopifnot(identical(as.integer(sort(adipo_by_patient[held], decreasing = TRUE)),
                    c(157L, 147L, 127L, 71L)))
stopifnot(sum(adipo_by_patient) == 938)
cat("held-out:", paste(held, collapse = ","), "\n")
cat("adipocytes left:", sum(adipo_by_patient) - sum(adipo_by_patient[held]), "\n")

# --------------------------------------------- CPM means (linear) -------------
cpm <- sweep(as.matrix(sub), 2, tot, "/") * 1e6
cpm_mean <- (cpm %*% grp) %*% diag(1 / colSums(grp))
colnames(cpm_mean) <- COMP
adipo_cpm <- data.table(comp = factor(COMP, levels = COMP),
                        cpm  = as.vector(cpm_mean["ADIPOQ", ]),
                        pct  = as.vector(pct["ADIPOQ", ]))
fwrite(adipo_cpm, file.path(RES, "sc_adipoq_cpm.csv"))

# ------------------------------------- per-cell score, patient x compartment --
SG6 <- c("SREBF1", "SCD", "HMGCR", "ACLY", "PPARG", "FASN")
zg  <- t(scale(t(norm[SG6, ])))              # z each gene across all cells
sc  <- colMeans(zg)                          # six-gene cell score
dsc <- data.table(sample = cd$sample, comp = cd$comp, sc = sc)
agg <- dsc[, .(score = mean(sc), n = .N), by = .(sample, comp)]
fwrite(agg, file.path(RES, "sc_patient_score.csv"))

# the panel's own claim, asserted.  Three patients are near-ties rather than
# reversals, so the guard is stated on differences, not on which.max:
#   P2  adipocyte 0.201 vs Adipo diff 0.201  (tie)
#   P12 adipocyte -0.044 vs Immune   -0.039  (diff 0.005; only 12 adipocytes)
#   P8  adipocyte  0.226 vs Tumor     0.233  (diff 0.007)
r <- as.matrix(dcast(agg, sample ~ comp, value.var = "score")[, ..COMP])
stopifnot(sum(r[, 1] > r[, 3]) == 16L)      # above tumor cells in 16/17
stopifnot(sum(r[, 1] > r[, 5]) == 17L)      # above stromal cells in 17/17
stopifnot(all(apply(r[, -1, drop = FALSE], 1, max) - r[, 1] < 0.01))
cat("adipocyte score above tumor in", sum(r[, 1] > r[, 3]), "/ 17 patients\n")
cat("largest shortfall vs any other compartment:",
    round(max(apply(r[, -1, drop = FALSE], 1, max) - r[, 1]), 4), "\n")

# ---------------------------------------------------------------- palette -----
PAL <- c("Adipocyte" = "#7A5C00", "Adipo diff" = "#E0A32E",
         "Tumor" = "#243B53", "Immune" = "#2E8B7A", "Stromal" = "#93A8B8")

theme_sc <- function() {
  theme_classic(base_size = 7) +
    theme(axis.line   = element_line(linewidth = 0.35, colour = "black"),
          axis.ticks  = element_line(linewidth = 0.35, colour = "black"),
          axis.text   = element_text(colour = "black", size = 6.2),
          axis.title  = element_text(colour = "black", size = 6.6),
          strip.text  = element_text(size = 6.4, face = "bold"),
          plot.tag    = element_text(size = 9, face = "bold"),
          panel.grid  = element_blank(),
          plot.margin = margin(2, 4, 2, 2))
}

# =============================================================== A  UMAP =====
set.seed(20261126)
ord <- order(match(cd$comp, c("Immune", "Stromal", "Tumor", "Adipo diff", "Adipocyte")))
pA <- ggplot(cd[ord, ], aes(umap1, umap2, colour = comp)) +
  geom_point(size = 0.12, stroke = 0, shape = 16) +
  scale_colour_manual(values = PAL, breaks = COMP,
                      labels = paste0(COMP, " (", format(as.integer(table(cd$comp)[COMP]), big.mark = ","), ")")) +
  guides(colour = guide_legend(override.aes = list(size = 1.5, shape = 16),
                               ncol = 3, byrow = TRUE)) +
  labs(x = "UMAP-1", y = "UMAP-2", tag = "A") +
  coord_fixed(ratio = 1) +
  theme_sc() +
  theme(legend.position = "bottom", legend.direction = "vertical",
        legend.title = element_blank(), legend.text = element_text(size = 5.6),
        legend.key.height = unit(0.30, "cm"), legend.key.width = unit(0.30, "cm"),
        legend.spacing.y = unit(0.2, "pt"), legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(1, 0, 0, 0))

# ========================================================= B  markers ========
MK <- data.table(
  gene  = c("PTPRC","CD3E","CD19","JCHAIN","CD68","LYZ","CPA3",
            "PECAM1","ACTA2","COL1A1","MSLN","HBB",
            "MDM2","CDK4","HMGA2",
            "ADIPOQ","PLIN1","FABP4","LPL"),
  set   = c(rep("Immune", 7), rep("Stromal", 5), rep("Tumor", 3), rep("Adipocyte", 4)))
MK[, gene := factor(gene, levels = rev(gene))]
dMK <- merge(gene_stats, MK, by = "gene")
dMK[, gene := factor(gene, levels = rev(levels(MK$gene)))]
dMK[, comp := factor(comp, levels = COMP)]
dMK[, z := (mean - min(mean)) / (max(mean) - min(mean)), by = gene]

dot_theme <- function() {
  theme_sc() +
    theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 6.0),
          axis.text.y = element_text(size = 6.0),
          strip.placement = "outside", strip.background = element_blank(),
          strip.text.y.left = element_text(angle = 90, size = 5.9),
          panel.spacing.y = unit(1.2, "pt"),
          legend.position = "right", legend.box = "vertical",
          legend.title = element_text(size = 5.6),
          legend.text  = element_text(size = 5.4),
          legend.key.height = unit(0.26, "cm"), legend.key.width = unit(0.26, "cm"),
          legend.spacing.y = unit(0.8, "pt"))
}

pB <- ggplot(dMK, aes(comp, gene)) +
  geom_point(aes(size = pct, fill = z), shape = 21, colour = "grey40", stroke = 0.15) +
  scale_size_area(max_size = 2.9, breaks = c(25, 50, 75), name = "% expressing") +
  scale_fill_gradient(low = "#EEF2F5", high = "#16232F", name = "scaled mean") +
  scale_x_discrete(expand = expansion(add = 0.45)) +
  facet_grid(set ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(x = NULL, y = NULL, tag = "B") + dot_theme()

# ========================================================= C  score genes ====
SG <- data.table(gene = SG6,
                 block = c(rep("de novo lipogenesis", 4), rep("adipocyte\nidentity", 2)))
dSG <- merge(gene_stats, SG, by = "gene")
dSG[, gene := factor(gene, levels = rev(SG$gene))]
dSG[, comp := factor(comp, levels = COMP)]
dSG[, z := (mean - min(mean)) / (max(mean) - min(mean)), by = gene]

pC <- ggplot(dSG, aes(comp, gene)) +
  geom_point(aes(size = pct, fill = z), shape = 21, colour = "grey40", stroke = 0.15) +
  scale_size_area(max_size = 3.0, breaks = c(10, 25, 50), guide = "none") +
  scale_fill_gradient(low = "#EEF2F5", high = "#16232F", guide = "none") +
  scale_x_discrete(expand = expansion(add = 0.45)) +
  facet_grid(block ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(x = NULL, y = NULL, tag = "C") +
  dot_theme() + theme(axis.text.y = element_text(size = 6.4, face = "italic"))

# ========================================================= D  composition =====
cnt_pat  <- dcast(pat, sample ~ comp, value.var = "n", fill = 0)     # absolute counts
frac_pat <- dcast(pat, sample ~ comp, value.var = "frac", fill = 0)
setorder(cnt_pat, Adipocyte)                                          # hold-out = top four by adipocyte count
comp_pat <- frac_pat[match(cnt_pat$sample, sample)]
comp_pat[, sample := factor(sample, levels = sample)]
comp_pat[, held := sample %in% held]
SORD <- levels(comp_pat$sample)                                       # patient order, reused by F

dD <- melt(comp_pat[, .(sample, Adipocyte, `Adipo diff`, Tumor, Immune, Stromal, held)],
           id.vars = c("sample", "held"), variable.name = "comp", value.name = "frac")
dD[, comp := factor(as.character(comp), levels = rev(COMP))]

pD <- ggplot(dD, aes(sample, frac, fill = comp)) +
  geom_col(width = 0.80, colour = "white", linewidth = 0.10) +
  scale_fill_manual(values = PAL, breaks = COMP) +
  scale_y_continuous(labels = function(v) paste0(v * 100, "%"),
                     breaks = c(0, 0.25, 0.5, 0.75, 1), expand = c(0, 0)) +
  labs(x = NULL, y = "Fraction of cells", tag = "D") +
  theme_sc() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5.6),
        legend.position = "none",
        plot.margin = margin(13, 4, 2, 2))

# the four patients held out of the reference carry a dagger on the tick label
hp <- which(levels(comp_pat$sample) %in% held)
stopifnot(identical(sort(hp), (nlevels(comp_pat$sample) - 3):nlevels(comp_pat$sample)))
pD <- pD + scale_x_discrete(labels = function(v) ifelse(v %in% held, paste0(v, "\u2020"), v))

# ========================================================= E  ADIPOQ ==========
adipo_cpm[, comp := factor(comp, levels = rev(COMP))]
pE <- ggplot(adipo_cpm, aes(cpm, comp)) +
  geom_segment(aes(yend = comp, x = 0.35, xend = cpm), linewidth = 0.35, colour = "grey65") +
  geom_point(aes(colour = comp), size = 2.4) +
  geom_text(aes(label = paste0(round(pct), "% expressing")), hjust = -0.35,
            size = 2.0, colour = "grey30") +
  scale_colour_manual(values = PAL, guide = "none") +
  scale_x_log10(limits = c(0.35, 3e4), breaks = c(1, 10, 100, 1000),
                labels = c("1", "10", "100", "1,000")) +
  labs(x = "ADIPOQ, mean CPM (log scale)", y = NULL, tag = "E") +
  theme_sc() +
  theme(axis.text.y = element_text(size = 6.2),
        plot.margin = margin(2, 4, 2, 2))

# ========================================================= F  score heatmap ===
dF <- merge(agg, data.table(sample = SORD, ord = seq_along(SORD)), by = "sample")
dF[, sample := factor(sample, levels = SORD)]
dF[, comp   := factor(as.character(comp), levels = COMP)]   # same order as panel D
NAD <- as.integer(table(cd$comp)["Adipocyte"])
adipo_n <- cnt_pat[match(SORD, sample), .(sample, n = Adipocyte)]
xlab_F <- ifelse(SORD %in% held, paste0(SORD, "\u2020"), SORD)

pF <- ggplot(dF, aes(sample, comp)) +
  geom_tile(aes(fill = score), colour = "white", linewidth = 0.45) +
  scale_fill_gradient2(low = "#3C6E9F", mid = "#F4F1EA", high = "#7A5C00",
                       midpoint = 0.15, name = "mean\nscore",
                       breaks = c(0, 0.5, 1.0)) +
  scale_x_discrete(labels = xlab_F, expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL, tag = "F") +
  theme_sc() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5.4),
        axis.text.y = element_text(size = 6.2),
        legend.position = "right", legend.title = element_text(size = 5.6),
        legend.text = element_text(size = 5.2),
        legend.key.height = unit(0.55, "cm"), legend.key.width = unit(0.22, "cm"),
        plot.margin = margin(5, 4, 2, 2))

# =========================================================== assembly =========
# numeric slots: 1=A, 2=B, 3=C, 4=D, 5=E, 6=F, so the tag letters run in
# reading order and D sits directly above F on the same patient axis
design <- "1122\n3344\n5566"
fig <- pA + pB + pC + pD + pE + pF +
  plot_layout(design = design, heights = c(1.00, 0.66, 0.60), widths = c(1, 1)) &
  theme(plot.tag = element_text(size = 9, face = "bold"))

ggsave(file.path(OUTD, "fig5.pdf"), fig, width = 6.5, height = 7.9,
       device = cairo_pdf)
ggsave(file.path(OUTD, "fig5.png"), fig, width = 6.5, height = 7.9,
       dpi = 300, bg = "white")
cat("[export] fig5\n")
