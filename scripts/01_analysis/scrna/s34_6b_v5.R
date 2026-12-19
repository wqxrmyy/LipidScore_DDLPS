## =============================================================================
## S34 · 6B v5: GSVA (pseudobulk)——★ Fixed v4’s “idling control” defect
##  ---------------------------------------------------------------------------
## v4 defects (self-evidenced, not other-evidenced):
## Expression matrix present <- intersect(kept, rownames(obj)) only retains "after eliminating six genes"
## Of the 4650 genes → the 6 genes in the full gene set do not exist in the matrix at all →
## g_full is mathematically identical to g_cln → reported by v4
## "Spearman=1.000 | average |rho| 0.234 -> 0.234 | average decrease 0.000"
## It is **idle control (no-op)** and cannot be used as evidence of "cycle magnitude = 0".
## v5 fixes:
## ① The matrix retains the complete union present <- intersect(lost_union, rownames(obj))
## (4656, including six scored genes) → full / clean truly comparable;
## ② Added part E: full -> clean changes of single column "gene set containing six scored genes"
## = loop endpoint; also report the position of the maximum/median |delta|;
## ③ The clean set reads are compared with v4 (the matrix contains 6 more genes that are not in the clean set,
## GSVA uses only the genes inside each set → clean reads should reproduce v4 bit by bit and serve as cross-validation).
## Output: _work/s34_6b_report.txt/fig6_data/pathway_vs_score.csv
## =============================================================================
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(GSVA); library(msigdbr) })

W <- file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work")
FIG <- file.path(W, "p5_figures/fig6_data"); dir.create(FIG, showWarnings = FALSE)
LOG <- file.path(W, "s34_6b_report.txt"); if (file.exists(LOG)) file.remove(LOG)
A <- function(...) { s <- paste0(...); cat(s, "\n", sep = ""); cat(s, "\n", sep = "", file = LOG, append = TRUE) }

SCORE6 <- c("SREBF1", "SCD", "HMGCR", "ACLY", "PPARG", "FASN")

A("===============================================================================")
A("S34 6B v5  pathway activity (GSVA pseudobulk) — v4 no-op ctrl FIXED   ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
A("===============================================================================")

obj <- readRDS(file.path(W, "s39_seurat.s6.rds")); md <- obj[[]]
A("loaded: ", paste(dim(obj), collapse = " x "))

## ----A-PPARG (Gene-by-Cell Across Cells z)------------------------------------------------
G5 <- intersect(setdiff(SCORE6, "PPARG"), rownames(obj))
M5 <- as.matrix(GetAssayData(obj, assay = "RNA", layer = "data")[G5, , drop = FALSE])
md$score_noPPARG <- as.numeric(Matrix::colMeans(t(scale(t(M5)))))
A(sprintf("score_noPPARG: genes=%d  sd=%.4f  rho vs AUCell=%.4f",
          length(G5), sd(md$score_noPPARG), cor(md$score_noPPARG, md$score_aucell, method = "spearman")))
A("")

## ----Pathway set: full / clean (same batch of pathways, six genes are deleted one by one) -----------------------
h <- msigdbr(species = "Homo sapiens", collection = "H")
k <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_LEGACY")
key <- grep("MTOR|PPAR|FATTY_ACID|OXIDATIVE|ADIPOCYTO|LIPID|INSULIN|GLYCOLYSIS", unique(k$gs_name), value = TRUE)
kk <- k[k$gs_name %in% key, ]
gs <- split(c(h$gene_symbol, kk$gene_symbol), c(h$gs_name, kk$gs_name))
gs <- lapply(gs, unique)
gs_clean_all <- lapply(gs, function(z) setdiff(z, SCORE6))
keepset <- sapply(gs_clean_all, length) >= 5
gs <- gs[keepset]; gs_clean <- gs_clean_all[keepset]
has6 <- sapply(gs, function(z) any(SCORE6 %in% z))
A(sprintf("gene sets: %d (including %d sets with six genes scored)", length(gs), sum(has6)))
for (nm in names(gs)[has6]) A(sprintf("[%s] contains %s", nm, paste(intersect(gs[[nm]], SCORE6), collapse = ",")))

lost_union <- unique(unlist(gs)); kept_union <- unique(unlist(gs_clean))
present <- intersect(lost_union, rownames(obj))          ## ★ 4656: Retain six genes
A(sprintf("matrix genes: full-union=%d clean-union=%d only full=%s -> used=%d",
          length(lost_union), length(kept_union),
          paste(setdiff(lost_union, kept_union), collapse = ","), length(present)))
A("")

## ---- Pool definition ------------------------------------------------------------------
isT <- md$L1 == "Tumor cells"
pools <- list(
  P1_tumor_all  = which(isT),
  P2_tumor_prog = which(isT & md$L2 %in% c("Invasion", "ECM remodeling", "Stemness", "Hypoxia", "Angiogenesis")),
  P3_adipo_diff = which(md$L2 == "Adipo diff"),
  P4_normal_adi = which(md$L1 == "Normal adipocytes")
)
smp <- md$sample
expr <- GetAssayData(obj, assay = "RNA", layer = "data")[present, , drop = FALSE]

tkeys <- unique(smp[pools$P1_tumor_all])
tum_score <- sapply(tkeys, function(z) mean(md$score_aucell[pools$P1_tumor_all][smp[pools$P1_tumor_all] == z]))
tum_score_np <- sapply(tkeys, function(z) mean(md$score_noPPARG[pools$P1_tumor_all][smp[pools$P1_tumor_all] == z]))
names(tum_score) <- names(tum_score_np) <- tkeys

res_list <- list()
for (pn in names(pools)) {
  ii <- pools[[pn]]; keys <- unique(smp[ii])
  M <- sapply(keys, function(z) Matrix::rowMeans(expr[, ii[smp[ii] == z], drop = FALSE]))
  nc <- sapply(keys, function(z) sum(smp[ii] == z))
  keep <- nc >= 5
  A(sprintf("---- %s : cells=%d pseudobulk=%d (>=5 cells: %d) ----", pn, length(ii), length(keys), sum(keep)))
  g_full <- gsva(gsvaParam(M, gs),       verbose = FALSE)   ## ★ True full: The matrix contains six genes
  g_cln  <- gsva(gsvaParam(M, gs_clean), verbose = FALSE)
  own_score <- sapply(keys, function(z) mean(md$score_aucell[ii][smp[ii] == z]))
  for (gi in rownames(g_cln)) {
    v <- as.numeric(g_cln[gi, ]); vf <- as.numeric(g_full[gi, ])
    ok <- keep & is.finite(v) & is.finite(vf)
    if (sum(ok) < 8) next
    ts <- tum_score[keys[ok]]; tn <- tum_score_np[keys[ok]]
    c1 <- suppressWarnings(cor.test(ts, v[ok],  method = "spearman"))
    c2 <- suppressWarnings(cor.test(tn, v[ok],  method = "spearman"))
    c3 <- suppressWarnings(cor.test(own_score[ok], v[ok], method = "spearman"))
    c4 <- suppressWarnings(cor.test(ts, vf[ok], method = "spearman"))
    res_list[[length(res_list) + 1]] <- data.frame(
      pool = pn, pathway = gi, n = sum(ok),
      rho_tum = unname(c1$estimate), P_tum = c1$p.value,
      rho_tum_noPP = unname(c2$estimate), P_tum_noPP = c2$p.value,
      rho_own = unname(c3$estimate), P_own = c3$p.value,
      rho_tum_FULL = unname(c4$estimate), P_tum_FULL = c4$p.value)
  }
}
tab <- do.call(rbind, res_list)
tab$q_tum <- p.adjust(tab$P_tum, "BH")
tab$q_tum_noPP <- p.adjust(tab$P_tum_noPP, "BH")

A("")
A("===============================================================================")
A("-- A. Cycle magnitude: rho (full, six genes included) vs rho (clean, six genes deleted) of the same pathway --")
A("===============================================================================")
cc <- cor(tab$rho_tum, tab$rho_tum_FULL, method = "spearman")
A(sprintf("Spearman(rho_clean, rho_full) = %.4f | average |rho| full=%.4f -> clean=%.4f | average drop %.4f | maximum single episode drop %.4f",
          cc, mean(abs(tab$rho_tum_FULL)), mean(abs(tab$rho_tum)),
          mean(abs(tab$rho_tum_FULL)) - mean(abs(tab$rho_tum)),
          max(abs(tab$rho_tum_FULL - tab$rho_tum))))

A("")
A("===============================================================================")
A("-- B. clean pathway activity vs tumor-cell score (cross-compartment / circularity-free) --")
A("===============================================================================")
o <- order(-abs(tab$rho_tum))
A(sprintf("%-14s %-46s %3s %9s %10s %10s %9s", "pool", "pathway", "n", "rho_tum", "P", "q(BH)", "rho_FULL"))
for (i in o[seq_len(min(30, nrow(tab)))])
  A(sprintf("%-14s %-46s %3d %+9.4f %10.3g %10.3g %+9.4f",
            tab$pool[i], tab$pathway[i], tab$n[i], tab$rho_tum[i], tab$P_tum[i], tab$q_tum[i], tab$rho_tum_FULL[i]))

A("")
sig <- tab[tab$q_tum < 0.05, ]
A(sprintf("★ pathways with FDR<0.05: %d / %d", nrow(sig), nrow(tab)))
if (nrow(sig)) for (i in seq_len(min(25, nrow(sig))))
  A(sprintf("  * %-14s %-46s rho=%+.3f P=%.3g q=%.3g (full rho=%+.3f)",
            sig$pool[i], sig$pathway[i], sig$rho_tum[i], sig$P_tum[i], sig$q_tum[i], sig$rho_tum_FULL[i]))

A("")
A("-- C. mTOR / PPAR-related pathway panel --")
sel <- grep("MTOR|PPAR|FATTY_ACID|OXIDATIVE|ADIPOCYTO", tab$pathway)
ss <- tab[sel, ]; ss <- ss[order(ss$P_tum), ]
A(sprintf("%-14s %-46s %3s %9s %10s %10s %9s", "pool", "pathway", "n", "rho_tum", "P", "q(BH)", "rho_FULL"))
for (i in seq_len(min(24, nrow(ss))))
  A(sprintf("%-14s %-46s %3d %+9.4f %10.3g %10.3g %+9.4f",
            ss$pool[i], ss$pathway[i], ss$n[i], ss$rho_tum[i], ss$P_tum[i], ss$q_tum[i], ss$rho_tum_FULL[i]))

A("")
A("-- D. A-PPARG sensitivity analysis (the x-axis is replaced by scores without PPARG, clean set) --")
o2 <- order(-abs(tab$rho_tum_noPP))
A(sprintf("%-14s %-46s %3s %11s %10s", "pool", "pathway", "n", "rho_noPP", "P"))
for (i in o2[seq_len(min(15, nrow(tab)))])
  A(sprintf("%-14s %-46s %3d %+11.4f %10.3g",
            tab$pool[i], tab$pathway[i], tab$n[i], tab$rho_tum_noPP[i], tab$P_tum_noPP[i]))

A("")
A("-- D2. Three PPAR/fatty-acid pathways: with-PPARG score vs without-PPARG score --")
p3 <- c("KEGG_PPAR_SIGNALING_PATHWAY", "KEGG_FATTY_ACID_METABOLISM",
        "KEGG_BIOSYNTHESIS_OF_UNSATURATED_FATTY_ACIDS", "HALLMARK_FATTY_ACID_METABOLISM")
dd <- tab[tab$pathway %in% p3, ]
A(sprintf("%-14s %-46s %3s %11s %11s %9s", "pool", "pathway", "n", "rho(A)", "rho(A-PPARG)", "delta"))
for (i in seq_len(nrow(dd)))
  A(sprintf("%-14s %-46s %3d %+11.4f %+11.4f %+9.4f",
            dd$pool[i], dd$pathway[i], dd$n[i], dd$rho_tum[i], dd$rho_tum_noPP[i],
            dd$rho_tum_noPP[i] - dd$rho_tum[i]))

A("")
A("-- E. ★ Loop endpoint: gene set containing the six scored genes, full -> clean --")
h6 <- tab[tab$pathway %in% names(gs)[has6], ]
h6$d_rho <- h6$rho_tum - h6$rho_tum_FULL
h6 <- h6[order(-abs(h6$d_rho)), ]
A(sprintf("%-14s %-46s %3s %9s %9s %9s", "pool", "pathway", "n", "rho_full", "rho_clean", "delta"))
for (i in seq_len(min(40, nrow(h6))))
  A(sprintf("%-14s %-46s %3d %+9.4f %+9.4f %+9.4f",
            h6$pool[i], h6$pathway[i], h6$n[i], h6$rho_tum_FULL[i], h6$rho_tum[i], h6$d_rho[i]))
A(sprintf("  max |delta| = %.4f   median = %.4f   (six-gene set %d rows / full table %d rows)",
          max(abs(h6$d_rho)), median(abs(h6$d_rho)), nrow(h6), nrow(tab)))

write.csv(tab, file.path(FIG, "pathway_vs_score.csv"), row.names = FALSE)
A("")
A("wrote: pathway_vs_score.csv")
A("DONE")
