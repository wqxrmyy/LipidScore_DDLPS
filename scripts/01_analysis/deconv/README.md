# deconv — deconvolution and benchmark branch

New in v1.2.0; this branch did not exist in v1.1.0.

The single-cell reference is GSE221493 (101,890 annotated cells, 17 patients).
`s500_build_ref.R` keeps the in-spec groups (DD, WD, WDLPS, PeriAdipo, Lipoma),
maps the 23 cell classes onto 10 compartments and downsamples to at most 200
cells per patient x compartment (seed 20261125); the released `ref_sce.rds` is
49,632 genes x 23,885 cells from 17 patients. Three routes are then run on
GSE221492 (53 samples): MuSiC (`s501`, `s502`), BayesPrism (`s503`) and a local
nu-SVR implementation of CIBERSORT (`s511`). `s504` builds 72 mixtures with a
known adipocyte fraction from held-out patients (3 Poisson replicates at 20 M
reads x 6 fractions x 4 patients) and the same mixtures are deconvolved by
MuSiC (`s504`), BayesPrism (`s506`), plain NNLS (`s507`) and CIBERSORT (`s512`).
The remaining scripts are the sensitivity checks quoted in the manuscript:
leave-one-patient-out (`s509`, `s514b`), depth adjustment and zero inflation
(`s514`, `s514_summary`), the reference-free panel comparison (`s514f2`, emitted
per sample by `fig_inputs/s518_dump_panel_scores.R`) and the TCGA-SARC gate
(`s513`, `s514e`).

## Chain

Paths below are relative to `LPS_DATA_ROOT`; outputs land in `results/` unless
stated otherwise.

| # | Script | Reads | Writes |
|---:|---|---|---|
| 1 | `s500_build_ref.R` | `LPS_WORK_ROOT/_work/ddlps_fig6_atlas/t001_cell_meta.csv`, `LPS_WORK_ROOT/_work/gse221493/raw_matrix.rds` | `ref_sce.rds` |
| 2 | `s501_music_gse221492.R` | `ref_sce.rds`, GSE221492 raw counts | `music_prop_gse221492.{rds,csv}`, `music_vs_score_gse221492.csv`, `scatter_music_score.png` |
| 3 | `s502_music5_gse221492.R` | `ref_sce.rds`, GSE221492 raw counts | `music5_prop.rds`, `music5_gse221492.csv`, `music5_summary.txt` |
| 4 | `s503_bayesprism_gse221492.R` | `ref_sce.rds`, GSE221492 raw counts | `bp_prism.rds`, `bp_obj.rds`, `bp_frac.rds`, `bp_frac_gse221492.csv`, `bp_summary.txt` |
| 5 | `s504_pseudobulk_benchmark.R` | `ref_sce.rds` | `ref_holdout.rds`, `sim_counts.rds`, `sim_truth.csv`, `benchmark_music.{csv,txt}` |
| 6 | `s505_prep_cibersortx.R` | `ref_sce.rds`, GSE221492 raw counts | `cibersortx/signature_5ct_full.txt`, `cibersortx/signature_5ct.txt`, `cibersortx/signature_10ct_full.txt`, `cibersortx/mixture_GSE221492.txt`, `cibersortx/signature_5ct_cellcounts.tsv`, `cibersortx/cibersortx_prep_summary.txt` |
| 7 | `s506_bayesprism_benchmark.R` | `ref_holdout.rds`, `sim_counts.rds`, `sim_truth.csv` | `bp_bench_prism.rds`, `bp_bench_obj.rds`, `bp_bench_frac.rds`, `benchmark_bayes.{csv,txt}` |
| 8 | `s507_nnls_benchmark.R` | `ref_holdout.rds`, `sim_counts.rds`, `sim_truth.csv` | `benchmark_nnls.{csv,txt}` |
| 9 | `s512_benchmark_cibersort.R` | `cibersortx/signature_5ct.txt`, `sim_counts.rds`, `sim_truth.csv` | `benchmark_cibersort.txt`, `benchmark_cibersort_detail.csv` |
| 10 | `s511_cibersort_svr.R` | `cibersortx/signature_5ct.txt`, `cibersortx/mixture_GSE221492.txt` | `CIBERSORTx_Results.txt`, `cibersort_local_summary.{csv,txt}` |
| 11 | `s508_compare_methods.R` | `music5_gse221492.csv`, optional `bp_frac_gse221492.csv` and `CIBERSORTx_Results*.txt`, GSE221492 raw counts | `methods_comparison.{csv,txt}` |
| 12 | `s509_loo_bias.R` | `ref_sce.rds` | `loo_bias.{csv,txt}` |
| 13 | `s514b_lopo.R` | `ref_sce.rds`, GSE221492 raw counts | `bulk_cpm.rds`, `music5_lopo_gse221492.csv` |
| 14 | `s514_qc_adj.R` | `music5_gse221492.csv`, GSE221492 raw counts | `music5_qc_adj.csv` |
| 15 | `s514_summary.R` | `music5_lopo_gse221492.csv`, `music5_qc_adj.csv` | `lopo_compare.csv` |
| 16 | `s514f2_reffree.R` | `bulk_cpm.rds`, `music5_qc_adj.csv` | stdout only (reference-free panel correlations) |
| 17 | `s513_gates_tcga.R` | `ref_sce.rds`, `data/TCGA_SARC/raw/TCGA_*` | `gate_tcga.{csv,txt}` |
| 18 | `s514e_tcga_batch.R` | `gate_tcga.csv`, `data/TCGA_SARC/raw/TCGA_clinical_real.csv` | stdout only (centre / grade adjustment) |

## Notes

* Seeds: `s500`, `s504`, `s509`, `s511` set `seed = 20261125`.
* `s508` is tolerant by design: BayesPrism and CIBERSORTx outputs are optional,
  so the table can be refreshed before those two have finished.
* `s513` adopts the copy-number cluster, purity, grade and mitotic-rate columns
  of the published TCGA-SARC clinical table; it does not re-derive them.
* `s510_md2docx.py` from the same working set is a manuscript builder, not
  analysis code, and is not part of this release. Neither are `s515`-`s517`
  (manuscript bookkeeping).
