suppressPackageStartupMessages({ library(Seurat) })
W <- file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work")
LOG <- file.path(W, "s39_s4_fixcol_report.txt")
sink(LOG, split = TRUE)
say <- function(...) cat(sprintf(...), "\n")

say("== Correct metadata column name: grade -> subtype_code ==")
say("Basis: the raw annotation file has 10 columns, actually barcode/patient/tissue/site/cluster/L1/L2/L3/umap1/umap2,")
say("      there is no grade column; col5 is a 43-cluster subtype code (cross-purity with L1/L2/L3 all 1.000000).")
say("Time: %s", format(Sys.time()))

f <- file.path(W, "s39_seurat.s4.rds")
so <- readRDS(f)
say("\nloaded: %d genes x %d cells", nrow(so), ncol(so))
say("cols before change: %s", paste(colnames(so@meta.data), collapse = ", "))

stopifnot("grade" %in% colnames(so@meta.data))
old_vals <- as.character(so@meta.data[["grade"]])
say("\ncolumn to change, grade: uniq = %d", length(unique(old_vals)))

so[["subtype_code"]] <- factor(old_vals)
so[["grade"]] <- NULL

say("After modification cols: %s", paste(colnames(so@meta.data), collapse = ", "))

# read back verification
new_vals <- as.character(so@meta.data[["subtype_code"]])
say("\nCheck:")
say("The value is exactly the same: %s", identical(sort(unique(old_vals)), sort(unique(new_vals))))
say("Bit by bit consistent: %s", all(old_vals == new_vals))
say("  subtype_code uniq : %d", length(unique(new_vals)))
say("grade removed: %s", !("grade" %in% colnames(so@meta.data)))
say("Contingency of subtype_code and L3 (first 5 sets of examples):")
tb <- table(so@meta.data[["subtype_code"]], so@meta.data[["L3"]])
top <- order(-rowSums(tb))[1:5]
for (i in top) {
  r <- tb[i, ]; r <- r[r > 0]
  say("    %-10s -> %s", rownames(tb)[i],
      paste(sprintf("%s(%d)", names(r), as.integer(r)), collapse = "; "))
}

saveRDS(so, f, compress = "gzip")
say("\nresaved: %.1f MB", file.size(f) / 1048576)

# read back disk confirmation
chk <- readRDS(f)
say("read back disk: %d cells | cols = %s", ncol(chk),
    paste(colnames(chk@meta.data), collapse = ", "))
say("grade no longer exists: %s", !("grade" %in% colnames(chk@meta.data)))
say("subtype_code exists: %s", "subtype_code" %in% colnames(chk@meta.data))
say("\nDONE_FIXCOL")
sink()
