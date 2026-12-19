# 01_analysis — analysis code

> This directory is a **public release set**, not a working archive. v1.1.0 removed 41 provenance-only scripts (writers of the manuscript, memory, limitations register and figure captions) from the 141 archived analysis scripts; the exclusion list is `dropped_analysis` in `../SELECTION.json`. v1.2.0 adds the deconvolution and figure-input branches, 20 scripts in total (18 in `deconv/`, 2 in `fig_inputs/`).

| Group | Directory | Scripts | Scope |
|---|---|---:|---|
| scRNA-seq (GSE221493) | `scrna/` | 51 | 10x matrix → QC/normalisation → UMAP → Harmony → L1/L2 annotation → score projection → Kitagawa decomposition |
| TCGA-SARC | `tcga/` | 31 | copy-number clusters / expression / purity / robustness → score revision and provenance → Harrell C and bootstrap |
| GSE cohort validation | `validation/` | 5 | HR, C-index and direction checks in GSE30929 / GSE21122 / GSE159659 |
| Data acquisition | `fetch/` | 6 | GEO/TCGA download and unpacking, cohort stratification, literature cross-check |
| Score definition and endpoints | `caliber/` | 7 | score formula, Ensembl check, four endpoints (OS/DSS/RFS/NTE), GSE30929 subgroup re-check |
| Deconvolution and benchmark | `deconv/` | 18 | GSE221493 reference construction → MuSiC / BayesPrism / CIBERSORTx → 72-mixture ground-truth benchmark → LOPO / depth correction / TCGA gates (new in v1.2.0) |
| Figure-input tables | `fig_inputs/` | 2 | per-sample tables `fig3_panel_scores.csv` and `fig4_12q_dosage.csv` (new in v1.2.0) |

## How paths work

Scripts no longer hard-code absolute paths of the developer machine; the project roots are read from environment variables at run time:

| Variable | Meaning | Default when unset |
|---|---|---|
| `LPS_DATA_ROOT` | project data root (where `data/` and `results/` live) | `.` |
| `LPS_WORK_ROOT` | internal working tree (the historical `_work/`) | `.` |
| `LPS_FIG_ROOT` | figure working root, corresponding to `scripts/02_figures/` | `.` |
| `R_BIN_DIR` | directory of the R executable (the few scripts that call `Rscript`) | `.` |

```sh
export LPS_DATA_ROOT=$PWD        # repo root also holds data/ after download
export LPS_FIG_ROOT=$PWD/scripts/02_figures
```

## Chains reported in the manuscript

```
scRNA   s39_s1_matrix_dl → s3_read10x → s3b1_qc_norm → s3b2_umap → s4_batch_harmony
        → s5_keyclass → s6_score → s7_kitagawa → s9a_prep
TCGA    d7_cncluster → d12_p4_robustness → d15*_score_revision
        → s22_harrell_A_baseline → s22b_delta_boot → s149_tcga_endpoints_analysis
deconv  deconv/s500_build_ref → s501/s502 (MuSiC) → s503 (BayesPrism)
        → s504 (72 mixtures) → s506 / s507 / s512 (BayesPrism / NNLS / CIBERSORT)
        → s508 → s509 → s514b → s514 → s514_summary → s514f2
        → s513 → s514e ; figure-input deconvolution tables: fig_inputs/s518 → fig3_panel_scores.csv,
          fig_inputs/s519 → fig4_12q_dosage.csv
```

> Relation to the other modules: `scripts/07_bulk_validation/` is the two-implementation cross-check module for GSE221492 (the paired analysis of the 2026-11 manuscript; not part of the current paper), and `scripts/09_qc/` asserts the values printed in the manuscript. This directory is the analysis code that produces the figures and tables.
