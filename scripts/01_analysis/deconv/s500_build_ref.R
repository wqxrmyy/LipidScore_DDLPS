# ---------------------------------------------------------------------------
# Repository copy for v1.2.0. Written as s500_build_ref.R for the 2026-11 BIB submission;
# new in v1.2.0 -- the deconvolution branch did not exist in v1.1.0.
# Authoring-machine paths were replaced by the repository variables; no
# calculation or assertion was changed.
# ---------------------------------------------------------------------------
# NOTE (v1.2.0): the header comment said "9 compartments"; the map below
# yields 10. Measured on the released ref_sce.rds: 49,632 genes x 23,885 cells,
# 17 patients -- AdipoDiff 3243, Adipocyte 938, B_plasma 1767, Endothelial 3235,
# Mast 651, Myeloid 3343, Pericyte_meso 2033, RBC 1919, T_NK 3356, Tumour 3400.
# s500_build_ref.R
# Build a single-cell reference (GSE221493) for MuSiC / BayesPrism.
# Input : raw_matrix.rds (49,632 x 102,753), t001_cell_meta.csv (101,890 annotated cells)
# Output: ref_sce.rds  (SingleCellExperiment, downsampled, 10 compartments)

# paths -- repository layout, see DATA_SOURCES.md
WK   <- file.path(Sys.getenv("LPS_WORK_ROOT", "."), "_work")
RES  <- file.path(Sys.getenv("LPS_DATA_ROOT", "."), "results")

suppressMessages({
  library(Matrix); library(data.table); library(SingleCellExperiment); library(S4Vectors)
})

OUT  <- RES
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

meta <- fread(file.path(WK, "ddlps_fig6_atlas", "t001_cell_meta.csv"))
KEEP_GROUPS <- c("DD", "WD", "WDLPS", "PeriAdipo", "Lipoma")   # in-spec only
meta <- meta[group %in% KEEP_GROUPS]
cat("cells kept (in-spec):", nrow(meta), "\n")

MAP <- c(
  "Adipo diff"         = "AdipoDiff",
  "Normal adipocytes"  = "Adipocyte",
  "T cells"            = "T_NK",
  "NK cells"           = "T_NK",
  "NKT cells"          = "T_NK",
  "B cells"            = "B_plasma",
  "Plasmocytes"        = "B_plasma",
  "Monocytes"          = "Myeloid",
  "Macrophages"        = "Myeloid",
  "DC"                 = "Myeloid",
  "MDSC"               = "Myeloid",
  "TAN"                = "Myeloid",
  "Mast cells"         = "Mast",
  "Endothelial cells"  = "Endothelial",
  "Pericytes"          = "Pericyte_meso",
  "Mesothelial cells"  = "Pericyte_meso",
  "RBC"                = "RBC",
  "Angiogenesis"       = "Tumour",
  "Cycling cells"      = "Tumour",
  "ECM remodeling"     = "Tumour",
  "Hypoxia"            = "Tumour",
  "Invasion"           = "Tumour",
  "Stemness"           = "Tumour"
)
meta[, cellType := MAP[cell_class]]
stopifnot(!any(is.na(meta$cellType)))
cat("compartments:\n"); print(meta[, .N, by = cellType][order(-N)])

# ---- downsample: <=200 cells per patient x compartment (seeded) -------------
set.seed(20261125)
meta[, idx := seq_len(.N)]
ds <- meta[, .SD[sample.int(.N, min(.N, 200L))], by = .(patient, cellType)]
cat("cells after downsampling:", nrow(ds), "\n")

# ---- load matrix and subset -------------------------------------------------
raw <- readRDS(file.path(WK, "gse221493", "raw_matrix.rds"))
stopifnot(all(ds$cell %in% colnames(raw)))
mat <- raw[, ds$cell, drop = FALSE]
rm(raw); gc()

sce <- SingleCellExperiment(
  assays  = list(counts = mat),
  colData = DataFrame(
    cell      = ds$cell,
    sample    = ds$patient,
    cellType  = ds$cellType,
    cell_class = ds$cell_class,
    group     = ds$group,
    row.names = ds$cell
  )
)
saveRDS(sce, file.path(OUT, "ref_sce.rds"))
cat("saved:", file.path(OUT, "ref_sce.rds"), "\n")
cat("dim:", paste(dim(sce), collapse = " x "), "\n")
print(table(sce$cellType))
cat("patients per compartment:\n")
print(table(sce$cellType, sce$sample))
