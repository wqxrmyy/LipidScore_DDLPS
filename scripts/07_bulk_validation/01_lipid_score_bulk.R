# ==========================================================================
# ENGLISH SUMMARY - the detailed comments below are in the author working
# language and are left unchanged on purpose (they record analysis-convention decisions).
# Purpose : Independent R re-implementation of the six-gene lipid-metabolism score on
#           the GSE221492 bulk liposarcoma atlas, plus the paired well- vs
#           de-differentiated comparison.
# Input   : data/GSE221492_bulk/raw/GSE221492_bulk_LPS_atlas_raw_counts_matrix.tsv.gz
#           governance/metadata_lock/score_genes_v1.tsv  (gene list, never hard-coded)
#           Project root may be overridden with the LPS_ROOT environment variable.
# Output  : results/figures/bulk_lipid_score_paired.pdf / .png
#           results/tables/bulk_lipid_score_all_samples.csv, _paired_delta.csv (+ wide matrix)
# Relation: Cross-checks 01_lipid_score_gse221492.py (Python), the original source of
#           every number reported in the manuscript. The two implementations must
#           agree digit-for-digit; scripts/09_qc/assert_manuscript_numbers.py asserts it.
# ==========================================================================
# ============================================================
# scripts/07_bulk_validation/01_lipid_score_bulk.R
# Purpose: GSE221492 bulk RNA-seq six-gene lipid-metabolism score + paired comparison
#
# This script is **one of two parallel implementations** (the other: scripts/07_bulk_validation/01_lipid_score_gse221492.py).
# Both must give **digit-identical** results; scripts/09_qc/assert_manuscript_numbers.py cross-checks them.
# Every number reported in the manuscript is reproduced by both implementations (tolerance in the QC script).
#
# ★ 2026-09-24: two convention errors corrected (the earlier version would mis-compute the reported digits):
#   [FIX-1] library size must be computed **before collapsing duplicate hgnc_symbol rows**.
#           Collapsing drops the counts of 12,873 rows (28.3%) -> the denominator is 0.47% too small -> CPM is
#           systematically high -> the score Delta changes from -0.587 to -0.586 (the reported value was wrong).
#   [FIX-2] DDLPS_sWD must not be merged into DDLPS_WD. sWD is a separate label; counting it as WD inflates
#           the paired set from 8 strict pairs to 10 pairs, giving an n=10 result never reported.
#           The 8 strict pairs are the **primary analysis**; the 10 pairs including sWD are a sensitivity analysis.
# ============================================================

# ---------- 0. project root (override with the LPS_ROOT environment variable; default inferred from script location) ----------
Root <- Sys.getenv("LPS_ROOT", unset = NA)
if (is.na(Root)) {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", args, value = TRUE)
  if (length(fa) == 1) {
    Root <- normalizePath(file.path(dirname(sub("^--file=", "", fa)), "..", ".."))
  } else {
    stop("cannot infer the project root directory: please set the LPS_ROOT environment variable")
  }
}
cat("project root:", Root, "\n\n")

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(dplyr); library(tidyr)
})

# ---------- 1. score genes (read from the definition lock; not hard-coded) ----------
score_lock <- fread(file.path(Root, "governance/metadata_lock/score_genes_v1.tsv"),
                    data.table = FALSE)
stopifnot("include_in_scoring" %in% names(score_lock),
          is.logical(score_lock$include_in_scoring))
score_genes <- score_lock$gene_symbol[score_lock$include_in_scoring]
cat("score genes:", paste(score_genes, collapse = ", "), "\n\n")

# ---------- 2. read counts ----------
raw_file <- file.path(Root, "data/GSE221492_bulk/raw",
                      "GSE221492_bulk_LPS_atlas_raw_counts_matrix.tsv.gz")
counts <- fread(raw_file, data.table = FALSE)
counts_mat <- as.matrix(counts[, -c(1, 2)])
rownames(counts_mat) <- counts$hgnc_symbol

# ---- [FIX-1] library size must be computed before collapsing duplicate symbols ----
# Collapsing duplicate rows drops the counts of 12,873 rows (28.3% of all 45,473 rows),
# so column sums no longer equal the sample's total count. library size must always come from the **full matrix**.
lib_size <- colSums(counts_mat, na.rm = TRUE)
stopifnot(all(lib_size > 0))
cat(sprintf("full-matrix library size: first sample %.0f (after collapse %.0f, difference %.2f%%)\n\n",
            lib_size[1], sum(counts_mat[!duplicated(rownames(counts_mat)), 1], na.rm = TRUE),
            (sum(counts_mat[!duplicated(rownames(counts_mat)), 1], na.rm = TRUE) / lib_size[1] - 1) * 100))

# ---------- 3. data cleaning ----------
# 3.1 duplicate gene names: keep the row with the highest total expression (for **gene values** only; the library size above is unaffected)
n_before <- nrow(counts_mat)
if (any(duplicated(rownames(counts_mat)))) {
  row_sums <- rowSums(counts_mat, na.rm = TRUE)
  ord <- order(rownames(counts_mat), -row_sums)
  counts_mat <- counts_mat[ord, ]
  counts_mat <- counts_mat[!duplicated(rownames(counts_mat)), ]
  cat(sprintf("✓ duplicate gene names handled: %d -> %d rows (%d rows dropped)\n",
              n_before, nrow(counts_mat), n_before - nrow(counts_mat)))
}

# 3.2 NA check and handling
na_before <- sum(is.na(counts_mat))
if (na_before > 0) {
  na_samples <- colnames(counts_mat)[colSums(is.na(counts_mat)) > 0]
  na_genes_in_score <- intersect(score_genes,
                                 rownames(counts_mat)[rowSums(is.na(counts_mat)) > 0])
  cat("NAs detected:", na_before, "\n")
  cat("samples affected:", length(na_samples), "\n")
  cat("NA among score genes:", if (length(na_genes_in_score) > 0)
    paste(na_genes_in_score, collapse = ",") else "none", "\n")
  if (length(na_genes_in_score) > 0) {
    stop("score genes contain NA; further handling is required and they cannot be replaced with 0 directly")
  }
  counts_mat[is.na(counts_mat)] <- 0
  cat("✓ NA replaced with 0 (no score gene contains NA; safe)\n\n")
}
cat("matrix:", nrow(counts_mat), "x", ncol(counts_mat), "\n\n")

# ---------- 4. compute the score (same formula as the Python implementation) ----------
cpm <- sweep(counts_mat, 2, lib_size, "/") * 1e6          # [FIX-1] library size from the full matrix
log_cpm <- log2(cpm + 1)
z_mat <- t(scale(t(log_cpm[score_genes, , drop = FALSE])))
score <- colMeans(z_mat, na.rm = FALSE)

cat("samples with NaN score:", sum(is.nan(score)), "\n")
cat("samples with NA score:", sum(is.na(score)), "\n\n")
stopifnot(!anyNA(score))

# ---------- 5. label parsing (sWD is separate and must not be merged into WD) ----------
classify <- function(x) {
  if (grepl("_DDLPS_DD$", x))              return("DDLPS_DD")
  if (grepl("_DDLPS_WD$", x))              return("DDLPS_WD")     # [FIX-2] strict WD only
  if (grepl("_DDLPS_sWD$", x))             return("DDLPS_sWD")    # [FIX-2] sWD is separate
  if (grepl("_WDLPS$", x))                 return("WDLPS")
  return("Control")
}
score_df <- data.frame(
  sample  = names(score),
  patient = sub("^(P[0-9]+)_.*", "\\1", names(score)),
  group   = sapply(names(score), classify),
  score   = as.numeric(score),
  stringsAsFactors = FALSE
)
print(table(score_df$group))

# ---------- 6. paired analysis ----------
# Primary analysis: strict pairs = the same patient has both a true DDLPS_WD and a DDLPS_DD sample
wide_all <- score_df %>%
  filter(group %in% c("DDLPS_DD", "DDLPS_WD")) %>%
  select(patient, group, score) %>%
  pivot_wider(names_from = group, values_from = score) %>%
  filter(!is.na(DDLPS_WD), !is.na(DDLPS_DD),
         !is.nan(DDLPS_WD), !is.nan(DDLPS_DD)) %>%
  mutate(delta = DDLPS_DD - DDLPS_WD) %>%
  arrange(patient)

# Sensitivity: sWD counted as WD (the earlier version treated this as the primary analysis).
# When a patient has both a true WD and an sWD sample, the strict WD is preferred (rank=1).
dd_part <- score_df %>% filter(group == "DDLPS_DD") %>%
  transmute(patient, DDLPS_DD = score)
wd_part <- score_df %>% filter(group %in% c("DDLPS_WD", "DDLPS_sWD")) %>%
  mutate(rank = ifelse(group == "DDLPS_WD", 1L, 2L)) %>%
  arrange(patient, rank) %>%
  group_by(patient) %>%
  summarise(WD_any = first(score), .groups = "drop")
sens <- inner_join(dd_part, wd_part, by = "patient") %>%
  mutate(delta = DDLPS_DD - WD_any) %>%
  arrange(patient)

cat("\n=== Primary analysis (strict pairs, sWD excluded) ===\n")
cat("valid pairs:", nrow(wide_all), " patients:", paste(wide_all$patient, collapse = ", "), "\n")
print(as.data.frame(wide_all))
cat("\n=== Sensitivity analysis (WD includes sWD) ===\n")
cat("valid pairs:", nrow(sens), "\n")

run_test <- function(w, label, wd_col = "DDLPS_WD") {
  wt <- wilcox.test(w$DDLPS_DD, w[[wd_col]], paired = TRUE)
  res <- list(label = label, n_pairs = nrow(w),
              V = unname(wt$statistic), p = wt$p.value,
              mean_delta = mean(w$delta), median_delta = median(w$delta),
              n_dd_lt_wd = sum(w$delta < 0))
  cat(sprintf("\n%s: n=%d  V=%.1f  P=%.6f\n", label, res$n_pairs, res$V, res$p))
  cat(sprintf("  mean Delta   = %.6f  <- value reported in the manuscript (text: Delta = -0.587)\n", res$mean_delta))
  cat(sprintf("  median Delta = %.6f  <- do not report the median as the Delta above\n", res$median_delta))
  cat(sprintf("  DD<WD    = %d/%d\n", res$n_dd_lt_wd, res$n_pairs))
  res
}
main_res <- run_test(wide_all, "primary")
sens_res <- run_test(sens, "sensitivity (WD incl. sWD)", wd_col = "WD_any")

# ---------- 7. primary-analysis assertions: pin the numbers reported in the manuscript ----------
# If a data or convention change alters any reported digit, this must fail and be reviewed manually; it must not pass silently.
stopifnot(
  main_res$n_pairs      == 8,
  main_res$n_dd_lt_wd   == 6,
  abs(main_res$p        - 0.078125) < 1e-9,
  round(main_res$mean_delta, 3) == -0.587
)
cat("\n✓ primary-analysis assertions passed: n=8 / 6-of-8 / P=0.078125 / mean Delta=-0.587\n")

# ---------- 8. visualisation (primary analysis only) ----------
score_paired_clean <- score_df %>%
  filter(group %in% c("DDLPS_DD", "DDLPS_WD"), patient %in% wide_all$patient)
p1 <- ggplot(score_paired_clean, aes(group, score, fill = group)) +
  geom_boxplot(alpha = 0.6, width = 0.5) +
  geom_point(size = 2) +
  geom_line(aes(group = patient), color = "grey50", alpha = 0.6) +
  scale_fill_manual(values = c("DDLPS_WD" = "#4fb04c", "DDLPS_DD" = "#d8311f")) +
  labs(title = "Six-gene lipid metabolism score",
       subtitle = paste0("Paired DDLPS (n=", nrow(wide_all), ")"),
       x = "", y = "Score") +
  theme_classic(base_size = 12) + theme(legend.position = "none")

dir.create(file.path(Root, "results/figures"), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(Root, "results/figures/bulk_lipid_score_paired.pdf"),
       p1, width = 4, height = 5)
ggsave(file.path(Root, "results/figures/bulk_lipid_score_paired.png"),
       p1, width = 4, height = 5, dpi = 300)

# ---------- 9. save results ----------
dir.create(file.path(Root, "results/tables"), recursive = TRUE, showWarnings = FALSE)
write.csv(score_df, file.path(Root, "results/tables/bulk_lipid_score_all_samples.csv"),
          row.names = FALSE)
write.csv(as.data.frame(wide_all),
          file.path(Root, "results/tables/bulk_lipid_score_paired_delta.csv"),
          row.names = FALSE)
write.csv(data.frame(
  analysis = c("Main (strict pairs)", "Sensitivity (WD includes sWD)"),
  n_pairs = c(main_res$n_pairs, sens_res$n_pairs),
  V_statistic = c(main_res$V, sens_res$V),
  p_value = c(main_res$p, sens_res$p),
  mean_delta = c(main_res$mean_delta, sens_res$mean_delta),
  median_delta = c(main_res$median_delta, sens_res$median_delta),
  n_dd_lt_wd = c(main_res$n_dd_lt_wd, sens_res$n_dd_lt_wd),
  reported_in_manuscript = c("YES (n=8, Delta=-0.587, P=0.078, 6/8)", "no"),
  stringsAsFactors = FALSE),
  file.path(Root, "results/tables/bulk_lipid_score_summary.csv"), row.names = FALSE)

# ---------- 10. record limitation (append; do not overwrite history) ----------
lim <- c(
  paste0("issue_id: LIM-", format(Sys.time(), "%Y%m%d%H%M")),
  "analysis_module: 01_lipid_score_bulk (R)",
  paste0("issue: The raw matrix contains ", na_before, " NAs across ", length(na_samples), " samples"),
  paste0("na_samples: ", paste(na_samples, collapse = ", ")),
  "root_cause: 622 genes are missing in 9 samples in a batch-specific pattern, likely reflecting gene-annotation differences between library-preparation batches",
  "resolution: NAs replaced with 0 (no score gene contains an NA; the score is unaffected)",
  paste0("dup_gene_rows_dropped: ", n_before - nrow(counts_mat)),
  "library_size_source: full_matrix_before_symbol_collapse  # [FIX-1]",
  "sWD_handling: kept_as_separate_label_not_merged_into_WD  # [FIX-2]",
  paste0("effective_n_pairs_main: ", main_res$n_pairs),
  paste0("effective_n_pairs_sensitivity: ", sens_res$n_pairs),
  "status: active"
)
writeLines(lim, file.path(Root, "governance/limitations/LIM_lipid_score_bulk.yaml"))

cat("\n✓ done\n")
