# 02_figures — figure code (6 main figures + S1/S2)

One script per figure; each script draws every panel of that figure, carries the
panel letters, recomputes every statistic it prints and asserts the result
against the value reported in the manuscript. Output is 6.5 in wide, PDF (cairo)
and 300 dpi PNG, into `out/` under `LPS_FIG_ROOT`.

| Figure | Panels | Script | Reads (under `LPS_DATA_ROOT/results/` unless noted) |
|---|---:|---|---|
| Fig 1 | 6 (A–F) | `fig1/fig1.R` | `{TCGA,GSE21122,GSE159659}_Score.csv`, `music5_gse221492.csv`, `gate_tcga.csv`, `bulk_cpm.rds`, `music5_qc_adj.csv`, `pathway_vs_score.csv` |
| Fig 2 | 3 (A–C) | `fig2/fig2.R` | `sc_gene_stats.csv` (written by `fig5/fig5.R`) |
| Fig 3 | 5 (A–E) | `fig3/fig3.R` | `fig3_panel_scores.csv`, `lopo_compare.csv` |
| Fig 4 | 6 (A–F) | `fig4/fig4.R` | `gate_tcga.csv`, `fig4_12q_dosage.csv`, `data/TCGA_SARC/raw/TCGA_clinical_real.csv` |
| Fig 5 | 6 (A–F) | `fig5/fig5.R` | `ref_sce.rds`; `LPS_WORK_ROOT/_work/p5_figures/fig5_data/umap_cells.csv.gz` |
| Fig 6 | 5 (A–E) | `fig6/fig6.R` | `benchmark_{music,nnls,bayes,cibersort_detail}.csv`, `loo_bias.csv`, `methods_comparison.csv` |
| Figure S1 | 3 (A–C) | `figS/figS.R` | `LPS_WORK_ROOT/_work/p5_figures/figS6_data/*.csv` |
| Figure S2 | 3 (A–C) | `figS/figS.R` | same as S1 |

**31 main-figure panels** in total. `panel_manifest.csv` lists one row per panel
with the script that draws it and the data files it reads — use it to go from a
panel to the code and from the code to the inputs.

## Run

```sh
export LPS_DATA_ROOT=/path/to/project   # holds data/ and results/
export LPS_FIG_ROOT=$PWD/scripts/02_figures
cd scripts/02_figures

Rscript fig5/fig5.R     # writes results/sc_*.csv first; fig2 reads sc_gene_stats.csv
Rscript fig1/fig1.R
Rscript fig2/fig2.R
Rscript fig3/fig3.R
Rscript fig4/fig4.R
Rscript fig6/fig6.R
Rscript figS/figS.R
```

## Numbering

The scripts were written before 2026-11-27, when the six main figures were
renumbered into first-appearance order (PI ruling). Each script header records
the pre-renumbering figure number it used to carry. Panel letters did not change.

`fig2/fig2.R`, `fig6/fig6.R` also emit a `*_print` twin without in-panel titles
(the submitted variant); `fig1`, `fig3`, `fig4`, `fig5` emit one title-free
object each.
