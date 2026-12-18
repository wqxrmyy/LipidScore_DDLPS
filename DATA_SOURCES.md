# Data sources

All datasets analysed are public. **No new sequence data were generated in this
study.** This file records the accessions and the per-file provenance needed to
rebuild the `data/` directory, which is excluded from version control, and the
derived single-cell inputs that the deconvolution branch reads from the work
tree (`_work/` under `LPS_WORK_ROOT`).

Downloaded artefacts are placed under `data/<accession>/raw/`. The recorded byte
sizes below are the sizes of the files actually analysed, so they can be used to
confirm a re-download is the same object.

---

## GSE221492 — bulk RNA-seq atlas of liposarcoma

Used by the deconvolution branch (`scripts/01_analysis/deconv/`) and by
`scripts/07_bulk_validation/` (retained module).

| | |
|---|---|
| Accession | GSE221492 |
| Portal | <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221492> |
| Composition | 53 samples / 41 patients — 17 dedifferentiated and 17 well-differentiated DDLPS components, 2 superficial well-differentiated components, 6 WDLPS, 5 lipomas, 5 peritumoural fat, 1 hibernoma |
| Strictly paired patients | 8 |

Required files:

| File | Bytes | Used for |
|---|---:|---|
| `GSE221492_bulk_LPS_atlas_raw_counts_matrix.tsv.gz` | 2,556,624 | **all reported statistics** |
| `GSE221492_bulk_LPS_atlas_log2_FPKM_counts_matrix.tsv.gz` | 2,728,365 | cross-checking only |

Expected layout:

```
data/GSE221492_bulk/raw/GSE221492_bulk_LPS_atlas_raw_counts_matrix.tsv.gz
data/GSE221492_bulk/raw/GSE221492_bulk_LPS_atlas_log2_FPKM_counts_matrix.tsv.gz
```

The matrix is tab-separated with the sample identifiers on the first line
(column 3 onward) and, per gene row, column 1 = Ensembl gene ID,
column 2 = `hgnc_symbol`.

> **Retrieval note.** These files are distributed as GEO supplementary files.
> The direct FTP host was not reachable from the authoring machine, so the
> download route is not asserted here; retrieve them through the GEO accession
> page above and verify against the recorded byte sizes.

---

## TCGA-SARC — discovery cohort (copy-number, outcome)

Used by `scripts/01_analysis/deconv/s513_gates_tcga.R`, `s514e_tcga_batch.R`,
`s519_tcga_12q_dosage.R` and by `scripts/02_figures/fig4/fig4.R`.
50 dedifferentiated liposarcomas, 23 deaths.

| File | Bytes | Used for |
|---|---:|---|
| `TCGA_clinical_real.csv` | 86,373 | 50 rows; `paper_CN.cluster`, `paper_purity`, `paper_FNCLCC.grade`, `paper_mitotic.rate`, `OS_time`, `OS_status` and the arm-level 12q13-15 dosage `paper_avg.CN.12q13.15` — inherited from the published annotation of the source study, not re-derived here |
| `TCGA_Score.csv` | 2,539 | 50 rows; six-gene score per sample (`Sample`, `Score`) |
| `TCGA_6genes_expr.rds` | 2,863 | expression of the six score genes (recomputation of the score) |
| `TCGA_LPS_real_counts.rds` | 3,404,325 | counts, MuSiC run in `s513` |
| `TCGA_LPS_real_log2cpm.rds` | 6,040,966 | log2 CPM, `ADIPOQ` and the adipocyte marker panels in `s513` |

Expected layout:

```
data/TCGA_SARC/raw/TCGA_clinical_real.csv
data/TCGA_SARC/raw/TCGA_Score.csv
data/TCGA_SARC/raw/TCGA_6genes_expr.rds
data/TCGA_SARC/raw/TCGA_LPS_real_counts.rds
data/TCGA_SARC/raw/TCGA_LPS_real_log2cpm.rds
```

TCGA-SARC data were obtained from the Genomic Data Commons
(<https://portal.gdc.cancer.gov/>). Copy-number cluster, tumour-purity and
12q13-15 dosage annotations were adopted from the published annotation
accompanying the source TCGA-SARC study.

---

## GSE221493 — single-cell atlas (the deconvolution reference)

| | |
|---|---|
| Accession | GSE221493 |
| Portal | <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221493> |
| Size | 49,632 features x 102,753 cells; 101,890 QC-passed annotated cells from 17 patients |

GEO supplementary files (downloaded by `scripts/01_analysis/scrna/s39_s1_matrix_dl.py`):

| File | Bytes |
|---|---:|
| `GSE221493_sc_LPS_atlas_raw_counts_matrix.mtx.gz` | 550,902,472 |
| `GSE221493_sc_LPS_atlas_raw_counts_features.tsv.gz` | 281,521 |
| `GSE221493_sc_LPS_atlas_raw_counts_barcodes.tsv.gz` | 473,368 |

The 10x reader (`scripts/01_analysis/scrna/s39_s3_read10x.R`) expects them under
`_work/gse221493/raw10x/` as `matrix.mtx.gz`, `features.tsv.gz`,
`barcodes.tsv.gz` and writes `_work/gse221493/raw_matrix.rds`
(421,756,457 bytes; 49,632 x 102,753).

Derived inputs read by the deconvolution branch and the figure scripts
(work tree, `LPS_WORK_ROOT/_work/`):

| File | Bytes | Contents | Written by |
|---|---:|---|---|
| `ddlps_fig6_atlas/t001_cell_meta.csv` | 10,055,978 | per-cell atlas metadata, 101,890 rows: `patient`, `tissue`, `group` (DD, WD, WDLPS, PeriAdipo, Lipoma, ...), `cell_class` (23 classes), `bucket`, `bucket3`, `sample_id`, `cell` | companion atlas project (`ddlps_fig6_atlas`, a column subset of the annotated Seurat object); not rebuilt by a script in this release |
| `gse221493/raw_matrix.rds` | 421,756,457 | counts matrix, 49,632 x 102,753 | `scripts/01_analysis/scrna/s39_s3_read10x.R` |
| `p5_figures/fig5_data/umap_cells.csv.gz` | 2,450,996 | UMAP coordinates and labels of the 101,890 cells (`barcode`, `umap1`, `umap2`, `celltype`, `L2`, `patient`, `tissue`, `bucket`, scores) | figure preparation; not rebuilt by a script in this release |
| `p5_figures/figS6_data/*.csv` | 61 KB | inputs of Figure S1/S2 (CellChat counts, RICTOR/CD36 layers, TAM3 ligand-receptor pairs, sample coupling, forest, paired pseudotime) | written during figure preparation; `cellchat_net_count.csv` and `slingshot_patientlevel.csv` by `scripts/01_analysis/scrna/s34_6c_cellchat.R` and `s34_6e_patientlevel.R`, the others by helpers not included in this release |

---

## Score files of the external cohorts

Read by `scripts/02_figures/fig1/fig1.R` (Fig. 1A) as
`results/TCGA_Score.csv`, `results/GSE21122_Score.csv`,
`results/GSE159659_Score.csv`. They hold one row per sample (`Sample`, `Score`),
the six genes z-scored within each cohort. The per-cohort score files for
GSE21122 and GSE159659 were written during the cohort validation
(`scripts/01_analysis/validation/`); the TCGA file is the one listed above.

---

## Cohorts referenced in the manuscript

| Accession | Role in the study | n |
|---|---|---|
| TCGA-SARC | discovery cohort, copy-number clusters | 50 DDLPS patients |
| GSE21122 | external cohort | 158 (149 sarcoma + 9 normal fat) |
| GSE159659 | external cohort, matched DD / WD / normal adipose | 45 (15 patients) |
| GSE30929 | survival validation (DFS) | 140 |
| GSE221492 | mixed series, bulk input of the deconvolution branch | 53 samples / 41 patients |
| GSE221493 | single-cell reference | 101,890 cells / 17 patients |

Portal: <https://www.ncbi.nlm.nih.gov/geo/>

---

## Annotation and metadata locks

These are **not** third-party downloads — they are frozen by this project and
are committed under `governance/metadata_lock/` so that the analysis inputs
cannot drift:

| File | Contents |
|---|---|
| `score_genes_v1.tsv` | the six score genes |
| `sample_manifest_v1.tsv` | per-sample cohort and component labels |
| `cell_type_annotation_v1.tsv` | single-cell annotation used by the atlas analysis |
| `pathways_v1.tsv` | pathway definitions |

The `.backup.tsv` counterpart of the sample manifest is retained for
traceability of a manual correction; see `governance/limitations/`.
